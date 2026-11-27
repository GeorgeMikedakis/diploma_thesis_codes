% =========================================================================
% SCRIPT: Dynamic_Simulation_Validation.m
% AUTHOR: Georgios S. Mikedakis
% UNIVERSITY: National Technical University of Athens (NTUA)
% SCHOOL: School of Chemical Engineering
% SUPERVISOR: Prof. Haralambos Sarimveis
% CO-SUPERVISOR: Dr. Athanassios Nikolakopoulos
% DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
%                 (SSbD) Framework to MPC Tuning in Nanoparticle 
%                 Manufacturing using Bayesian Multi-objective Optimization
%
% DESCRIPTION: Interactive validation script for closed-loop nanoparticle
% MPC performance. Evaluates dynamic setpoint tracking and multi-fault
% disturbance rejection, computes comprehensive SSbD metrics, and invokes
% automated post-simulation visualization suites.
%
% DEPENDENCIES:
%   - sim_data.mat    : Steady-state baseline and initialization data
%   - Closed_Loop.slx : Core Simulink MPC model architecture
%   - post_sim_visual.m : Function for automated plotting and results display
%   - DMC.m           : S-function for MPC control logic
%   - MoM_Model.m     : Plant dynamics based on Method of Moments
% =========================================================================

clear; clc; close all;
tic;

run_tag='last_admissible_point';       %--->change before every run
if ~exist(run_tag, 'dir')
    mkdir(run_tag);
end

log_filename=fullfile(run_tag, [run_tag, '_log.txt']);
diary(log_filename);
diary on;


%% ---Initialization & Setup---
load('sim_data.mat')
load_system('Closed_Loop');
Ts=1;                           % Sample Time (min)
mwAg=107.8682;                  % Molecular weight of Ag (g/mol)
mwAgNO3=169.87;                 % Molecular weight of AgNO3 (g/mol)
dens=10.5;                      % Density of AgNPs (g/cm^3)
dens_w=977.76;                  % Density of water at the operating temp of 70°C (g/L) (Source: Engineering Toolbox)
kv=1;                           % Shape factor of AgNPs (as defined in the core MoM_Model) (-)


%% ---DMC Controller Tuning Parameters---
q1=19.3930007799658;                                                     % State weighting matrix (penalizes tracking error) (CV: Lmean)
r1=0.0184413614677925;
r2=0.0207407182832988;
r3=0.116320629773154;
r4=0.0106438022264467;
r5=0.256841196378402;
r6=125.461670122886;
R=diag([r1, r2, r3, r4, r5, r6]);                           % Control weighting matrix (penalizes control moves) (6 MVs)
W1=1e4;                                                     % Slack variable penalty (lower bound)
W2=1e4;                                                     % Slack variable penalty (upper bound)
P=20;                                                       % Prediction horizon
C=10;                                                       % Control horizon


%% ---Constraints/Bounds for Visualization---
perc_bound_Lmean=50;                                                 % Hard constraint for mean diameter output deviation (%)
upper_bound_perc_flows=(700*60-flowrates(1))/flowrates(1)*100;       % Max allowable pump flow rate increase from baseline (%) (max: 700 μL/s = 42000 μL/min)
lower_bound_perc_flows=(0.040*60-flowrates(1))/flowrates(1)*100;     % Max allowable pump flow rate decrease from baseline (%) (min: 0.040 μL/min = 2.4 μL/min)


%% ---User Dynamic Inputs---
disp('<strong>======================================================</strong>');
disp('<strong>      DYNAMIC SIMULATION & CONTROLLER SETUP           </strong>');
disp('<strong>======================================================</strong>');
disp('[0]: Quick Run (Loads Default "Paper" Scenario)');
disp('[1]: Custom Setup (Interactive Mode)');
run_mode=input('Select Run Mode (0 or 1:): ');
num_iterations=1;

if run_mode==0
    disp('<strong>Loading standard scenario parameters...</strong>');
    T_sim_end=1440;
    D_sp_initial=50;
    t_step1=480;
    D_sp_step1=75;
    t_step2=960;
    D_sp_step2=60;
    tol_percent=1;
    duration_step=120;
    duration_ramp=60;
    t_dist_Ag=180;
    t_dist_SC=660;
    t_dist_TA=1080;
    perc_Ag=20;
    perc_SC=-15;
    perc_TA=18;
    T_period_TA=30;
else
    fprintf('\n');
    T_sim_end=input('Simulation Stop Time [min]: ');
    
    % Dynamic Setpoint of AgNP's mean diameter
    fprintf('\n<strong>--- Setpoint Tracking Definition [nm] ---</strong>\n');
    D_sp_initial=input('Initial Setpoint [nm]: ');
    t_step1=input('Time of 1st Setpoint Change [min]: ');
    D_sp_step1=input('Target Diameter at 1st Change [nm]: ');
    t_step2=input('Time of 2nd Setpoint Change [min]: ');
    D_sp_step2=input('Target Diameter at 2nd Change [nm]: ');
    tol_percent=input('Relative Tolerance Bound for Product Quality [%]: ');
    
    %---Disturbances---
    % Disturbances' Timing
    fprintf('\n<strong>--- Disturbances Setup (Timing & Duration) ---</strong>\n');
    t_dist_Ag=input('Start Time for AgNO3 Drift (Ramp) [min]: ');
    duration_ramp=input('Duration of AgNO3 Drift (Ramp) [min]: ');
    t_dist_SC=input('Start Time for Sodium Citrate Fault (Step) [min]: ');
    duration_step=input('Duration of Sodium Citrate Fault (Step) [min]: ');
    t_dist_TA=input('Start Time for Tannic Acid Oscillation (Wave Packet) [min]: ');
    T_period_TA=input('Period of Tannic Acid Oscillation [min]: ');
    
    % Disturbances' Magnitude
    fprintf('\n<strong>--- Disturbances Setup (Magnitudes) ---</strong>\n');
    perc_Ag=input('Max Magnitude of AgNO3 Ramp [% of SS]: ');                   % 1. AgNO3 Disturbance (RAMP)
    perc_SC=input('Magnitude of Sodium Citrate Step [% of SS]: ');              % 2. Sodium Citrate Disturbance (STEP)
    perc_TA=input('Max Amplitude of Tannic Acid Wave Packet [% of SS]: ');      % 3. Tannic Acid Disturbance (SINE)
end


%% --- Timeseries Generation (Common for both modes) ---
t_sp=0:Ts:T_sim_end;                                    % Time vector for D_sp
D_sp_values=D_sp_initial*ones(length(t_sp), 1);         % Initialize setpoint vector with the initial value
D_sp_values(t_sp>=t_step1)=D_sp_step1;                  % First step change
D_sp_values(t_sp>=t_step2)=D_sp_step2;                  % Second step change
D_sp_timeseries=timeseries(D_sp_values, t_sp);          % Create timeseries object for Simulink

% 1. AgNO3 Pulse (RAMP -> S-Curve Modeling Axial Dispersion at the 1st Setpoint)
t_mid_Ag=t_dist_Ag+duration_ramp/2;
spread_Ag=duration_ramp/4;
C_Ag_vec=concentrations(1)*(1+(perc_Ag/100)*0.5*(1+erf((t_sp(:)-t_mid_Ag)/spread_Ag)));   %concentrations(1): AgNO3 concentration at SS
C_Ag_ts=timeseries(C_Ag_vec, t_sp);

% 2. Sodium Citrate Pulse (STEP -> Sudden Actuator/Feed Fault at the 2nd Setpoint)
C_SC_dist=concentrations(6)*(1+perc_SC/100);            %concentrations(6): SC concentration at SS
C_SC_vec=concentrations(6)*ones(length(t_sp), 1);
C_SC_vec(t_sp>=t_dist_SC & t_sp<=(t_dist_SC+duration_step))=C_SC_dist;
C_SC_ts=timeseries(C_SC_vec, t_sp);

% 3. Tannic Acid Pulse (Discrete Symmetric Oscillations at the 3rd Setpoint)
duration_sine=7*T_period_TA;
C_TA_vec=concentrations(7)*ones(length(t_sp), 1);       %concentrations(7): TA concentration at SS
idx_TA=(t_sp>=t_dist_TA & t_sp<=(t_dist_TA+duration_sine));

% Extract time segment and force it to be a column vector
t_active=t_sp(idx_TA);
t_active=t_active(:)-t_dist_TA;

% Discrete amplitude scaling vector for 7 cycles
amp_scale=ones(length(t_active), 1);
amp_scale(t_active<T_period_TA)=1/10;                                % 1st Cycle
amp_scale(t_active>=T_period_TA & t_active<2*T_period_TA)=1/4;       % 2nd Cycle
amp_scale(t_active>=2*T_period_TA & t_active<3*T_period_TA)=1/2;     % 3rd Cycle
amp_scale(t_active>=3*T_period_TA & t_active<4*T_period_TA)=1;       % 4th Cycle (Peak)
amp_scale(t_active>=4*T_period_TA & t_active<5*T_period_TA)=1/2;     % 5th Cycle
amp_scale(t_active>=5*T_period_TA & t_active<6*T_period_TA)=1/4;     % 6th Cycle
amp_scale(t_active>=6*T_period_TA)=1/10;                             % 7th Cycle

% Generate final oscillatory disturbance
C_TA_vec(idx_TA)=concentrations(7)*(1+(perc_TA/100)*amp_scale.*sin((2*pi/T_period_TA)*t_active));
C_TA_ts=timeseries(C_TA_vec, t_sp);


%% --- AUTOMATED PARAMETER SWEEP LOOP ---
set_param('Closed_Loop', 'StopTime', num2str(T_sim_end));             % Update the Stop Time box in Simulink
set_param('Closed_Loop', 'SimulationMode', 'accelerator');            % Set simulation mode to Accelerator for faster execution in Simulink


%% ---Simulation Execution---
sim_tic=tic;                                                          % Start Simulink timer
simOut=sim('Closed_Loop');                                            % Run simulation
sim_time=toc(sim_tic);                                                % Stop Simulink timer
    
fprintf('Simulink Execution Time: %.1f minutes\n', sim_time/60);
disp('<strong>Evaluating Safety and Sustainability by Design (SSbD) Metrics...</strong>');


t_D_sp=simOut.logsout.getElement('D_sp').Values.Time;
D_sp_data=simOut.logsout.getElement('D_sp').Values.Data;

t_Di=simOut.logsout.getElement('Lmean').Values.Time;                  % Time vector for AgNP mean diameter
Di_data=simOut.logsout.getElement('Lmean').Values.Data;               % Mean diameter of AgNPs (nm)

t_M3=simOut.logsout.getElement('M3').Values.Time;                     % Time vector for 3rd Moment
M3_data=simOut.logsout.getElement('M3').Values.Data;                  % 3rd Moment (nm^3/L)

t_flows=simOut.logsout.getElement('Flows').Values.Time;               % Time vector for volumetric flows
flows_data=simOut.logsout.getElement('Flows').Values.Data;            % Volumetric flows (uL/min)
flows_data=reshape(flows_data, 6, [])';                               % Reshape flow data to [TimeSteps x Pumps]
Vout_data=sum(flows_data, 2);                                         % Total outlet volumetric flow (uL/min)


%% ---Post-Processing & Evaluation Metrics---
% Dynamic Diameter Acceptance Bounds
D_sp_tol=tol_percent/100;                                            % Convert percentage to decimal
D_upper=(1+D_sp_tol)*D_sp_data;                                      % Upper tolerance limit (off-spec threshold)
D_lower=(1-D_sp_tol)*D_sp_data;                                      % Lower tolerance limit (off-spec threshold)

% Initialization
N=length(t_Di);                                                      % Number of time steps (-)
lost_vol_curr=zeros(N, 1);                                           % Instantaneous lost volume (uL/min)
lost_mass_curr=zeros(N, 1);                                          % Instantaneous lost mass (g/min)
M3_scaling_factor=1e+20/1e+18;                                       % Scaling factor derived from MoM_Model dimensional analysis and M3 scaling in Simulink

for k=1:N   %k: time index
    if Di_data(k)>D_upper(k)||Di_data(k)<D_lower(k)
       lost_vol_curr(k)=Vout_data(k);                                             % Lost volumetric flow of AgNO3 solution (uL/min)
        
       % Unit Conversion: (g/cm^3)*(-)*(nm^3/L)*(1e-21 cm^3/nm^3)=g/L
       CB_mass_lost=dens*kv*M3_data(k)/M3_scaling_factor*(mwAg/mwAgNO3)*1e-21;    % Mass Concentration of AgNPs (g/L)
       % Unit Conversion: (g/L)*(uL/min)*(1e-6 L/uL)=g/min
       lost_mass_curr(k)=CB_mass_lost*Vout_data(k)*1e-6;                          % Lost mass flow (g/min)
    end
end


%---Integrals of Lost Product (3rd optimization objective, f3)---
Lost_Volume_uL=simpson_13(t_Di, lost_vol_curr);         % Total Lost volume of Ag solution (uL)
Lost_Product_g=simpson_13(t_Di, lost_mass_curr);        % Total lost product (AgNPs) mass (g)

%---Integral of Flow rates---
Total_Flow_Net=0;
for p=1:6
    flow_diff=flows_data(:, p)-flowrates(p);                          % Flow rate deviation from baseline (uL/min)
    Total_Flow_Net=Total_Flow_Net+simpson_13(t_flows, flow_diff);     % Total net volume deviation across all pumps (uL)
end

%---Energy Evaluation based on milliGAT Specs---
% Typical Power: 24V*1.4A=33.6 W or J/sec
% Standard/Max Flow Rate: 700 uL/sec
spec_energy=33.6/700;                   % Specific Energy Factor (J/uL)
Energy_J=Total_Flow_Net*spec_energy;    % Net energy deviation relative to baseline (J)


%---Carbon Footprint based on eCFR Title 40 Part 98 (EPA Guidelines) (1st optimization objective, f1)---
% Default CO2 Emission Factor (EF) for Natural Gas: 53.06 kg CO2/mmBtu (Weighted U.S. Average)
% Conversion: 1 mmBtu = 1,055,055,852.62 Joules
EF_EPA=53.06/1055055852.62;             % Emission factor (kgCO2/J)
CO2_emissions_kg=Energy_J*EF_EPA;       % Total CO2 emissions deviation (kg)


%---E-factor Evaluation (2nd optimization objective, f2)---
% 1. Calculate Total Mass In (Assumption: Dilute solution density approx. equal to water)
total_mass_in_flow=Vout_data*dens_w*1e-6;                                   % Total mass flow in (g/min) (Conversion: (uL/min)*(g/L)*(1e-6 L/uL)=g/min)
Total_Mass_In_g=simpson_13(t_Di, total_mass_in_flow);                       % Total mass in (g)

% 2. Product Mass Calculation
Ag_mass_conc_all=dens*kv*M3_data/M3_scaling_factor*(mwAg/mwAgNO3)*1e-21;    % Mass concentration of AgNPs (g/L)
Ag_mass_flow_all=Ag_mass_conc_all.*Vout_data*1e-6;                          % Mass flow of AgNPs (g/min)
    
% 3. E-factor Calculation
Total_Product_Mass_g=simpson_13(t_Di, Ag_mass_flow_all);                    % Total product mass (g)
Total_Waste_g=Total_Mass_In_g-Total_Product_Mass_g;                         % Total waste mass (g)
E_factor_dimless=Total_Waste_g/Total_Product_Mass_g;                        % Dimensionless E-factor (-)
E_factor_kg_mg=E_factor_dimless*1e-6;                                       % Scaled E-factor (kg_waste/mg_product)


%% --- Automated Admissibility & Tracking Check ---
window=30;
idx_check1=(t_Di>=(t_step1-window) & t_Di<=t_step1);
idx_check2=(t_Di>=(t_step2-window) & t_Di<=t_step2);
idx_check3=(t_Di>=(T_sim_end-window) & t_Di<=T_sim_end);

error1=max(abs(Di_data(idx_check1)-D_sp_initial)/D_sp_initial)*100;
error2=max(abs(Di_data(idx_check2)-D_sp_step1)/D_sp_step1)*100;
error3=max(abs(Di_data(idx_check3)-D_sp_step2)/D_sp_step2)*100;

is_admissible=(error1<=tol_percent & error2<=tol_percent & error3<=tol_percent);

Total_Runtime=toc;


%% --- Data Logging to Excel ---
excel_filename=fullfile(run_tag, [run_tag, '.xlsx']);

% Extract the actual R values used in the simulation
r_diag=diag(R);

% Logged variables (17 columns):
% [Q, r1, r2, r3, r4, r5, r6, LostVol(mL), LostMass(ug), Energy(J), CO2(g), Waste(g), Product(mg), E_factor_dim, E_factor_scaled, Exec_Time(min), Admissibility_Status]
current_results=[q1, r_diag(1), r_diag(2), r_diag(3), r_diag(4), r_diag(5), r_diag(6), Lost_Volume_uL/1000, Lost_Product_g*1e6, Energy_J, CO2_emissions_kg*1000, Total_Waste_g, Total_Product_Mass_g*1e3, E_factor_dimless, E_factor_kg_mg, sim_time/60, double(is_admissible)];
if ~isfile(excel_filename)
    headers={'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'Lost Volume [mL]', 'Lost Product [μg]', 'Energy [J]', 'CO2 [g]', 'Total Waste [g]', 'Total Product [mg]', 'E-factor [-]', 'E-factor [kg_waste/mg_product]', 'Exec_Time [min]', 'Admissibility Status'};
    writecell(headers, excel_filename, 'Sheet', 1, 'Range', 'A1');
end

writematrix(current_results, excel_filename, 'Sheet', 1, 'WriteMode', 'append');


%% ---Visualization Function Call---
post_sim_visual(t_Di, Di_data, t_D_sp, D_sp_data, D_sp_tol, Lost_Volume_uL, Lost_Product_g, Energy_J, CO2_emissions_kg, ...
    Total_Waste_g, Total_Product_Mass_g, E_factor_dimless, E_factor_kg_mg, t_flows, flows_data, t_sp, C_Ag_vec, ...
    C_SC_vec, C_TA_vec, T_sim_end, t_step1, t_step2, D_sp_initial, D_sp_step1, D_sp_step2, D_sp_values, Total_Runtime, run_tag);


%% --- Excel Formatting (COM Server Implementation) ---
try
    Excel=actxserver('Excel.Application');
    Workbook=Excel.Workbooks.Open(fullfile(pwd, excel_filename));
    Sheet=Workbook.Sheets.Item(1);
    
    HeaderRange=Sheet.Range('A1:Q1');
    HeaderRange.Font.Bold=true;
    HeaderRange.HorizontalAlignment=-4108;
    HeaderRange.VerticalAlignment=-4108;
    
    AllData=Sheet.UsedRange;
    AllData.HorizontalAlignment=-4108;
    AllData.VerticalAlignment=-4108;
    AllData.Columns.AutoFit;
    
    Workbook.Save();
    Workbook.Close();
    Excel.Quit();
    disp('<strong>Excel formatting applied successfully!</strong>');
catch
    disp('Excel formatting failed (ensure file is closed and Excel is installed).');
end

save(fullfile(run_tag, [run_tag, '.mat']));

diary off;
clean_txt=regexprep(fileread(log_filename), '</?strong>', '');
fid=fopen(log_filename, 'w');
fwrite(fid, clean_txt);
fclose(fid);



%% --- LOCAL FUNCTION: Composite Simpson's 1/3 Rule ---
function I=simpson_13(x, y)
    h=x(2)-x(1);                                                        % Step size (sampling interval)
    n=length(y);                                                        % Number of data points
    if mod(n, 2)==1                                                     % Odd number of points (even intervals): Simpson's 1/3 rule is directly applicable
        I=h/3*(y(1)+4*sum(y(2:2:end-1))+2*sum(y(3:2:end-2))+y(end));    % Composite Simpson's 1/3 Rule
    else                                                                % Even number of points (odd intervals): Hybrid Simpson's 1/3 and Trapezoidal rule
        I=h/3*(y(1)+4*sum(y(2:2:end-2))+2*sum(y(3:2:end-3))+y(end-1));  % Simpson's rule up to the (n-1)th point
        I=I+(h/2)*(y(end-1)+y(end));                                    % Trapezoidal rule for the final residual interval
    end
end