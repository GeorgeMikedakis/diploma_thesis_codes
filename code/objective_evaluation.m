function [fitness, current_results]=objective_evaluation(x_log, dq)
    % =========================================================================
    % FUNCTION: objective_evaluation.m
    % AUTHOR: Georgios S. Mikedakis
    % UNIVERSITY: National Technical University of Athens (NTUA)
    % SCHOOL: School of Chemical Engineering
    % SUPERVISOR: Prof. Haralambos Sarimveis
    % CO-SUPERVISOR: Dr. Athanassios Nikolakopoulos
    % DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
    %                 (SSbD) Framework to MPC Tuning in Nanoparticle 
    %                 Manufacturing using Bayesian Multi-objective Optimization
    %
    % DESCRIPTION: Core Simulink execution engine. Evaluates the high-fidelity 
    % nanoparticle manufacturing MPC model under dynamic setpoint changes and 
    % 3 distinct feed disturbances (AgNO3 drift, Citrate step fault, Tannic 
    % acid oscillation) for a given set of 7 logarithmic decision variables
    % [Q, r1..r6]. Calculates all SSbD metrics (Lost Product, Energy, CO2, 
    % E-factor) and streams results safely to a DataQueue.
    %
    % DEPENDENCIES:
    %   - sim_data.mat    : Steady-state baseline and initialization data
    %   - Closed_Loop.slx : Core Simulink MPC model architecture
    %   - DMC.m           : S-function for MPC control logic
    %   - MOM_Model.m     : Plant dynamics based on Method of Moments
    % =========================================================================

    % Check optional DataQueue input argument for parallel telemetry
    if nargin<2
        dq=[];
    end

    % Revert log-scaling back to physical domain parameters
    x_real=10.^x_log;
    q1=x_real(1);
    r_vals=x_real(2:7);
    R_mat=diag(r_vals);

    % Load all setup variables directly into worker Base Workspace
    evalin('base', 'load(''sim_data.mat'')');

    % Ensure Simulink block architecture is pre-loaded into worker memory
    if ~bdIsLoaded('Closed_Loop')
        load_system('Closed_Loop');
    end

    % Fetch static variables needed for calculations
    worker_data=load('sim_data.mat');
    flowrates=worker_data.flowrates;
    concentrations=worker_data.concentrations;


    %% --- Core Physical Constants & Setup ---

    Ts=1;                           % Sample Time (min)
    mwAg=107.8682;                  % Molecular weight of Ag (g/mol)
    mwAgNO3=169.87;                 % Molecular weight of AgNO3 (g/mol)
    dens=10.5;                      % Density of AgNPs (g/cm^3)
    dens_w=977.76;                  % Density of water at the operating temp of 70°C (g/L)
    kv=1;                           % Shape factor of AgNPs (as defined in the core MOM_Model) (-)


    %% --- DMC Controller Parameters ---

    W1=1e4;                         % Slack variable penalty (lower bound)
    W2=1e4;                         % Slack variable penalty (upper bound)
    P=20;                           % Prediction horizon
    C=10;                           % Control horizon


    %% --- Constraints & Bounds for Controller Architecture ---

    perc_bound_Lmean=50;                                                 % Soft constraint window for mean diameter (%)
    upper_bound_perc_flows=(700*60-flowrates(1))/flowrates(1)*100;       % Max allowable pump flow rate increase from baseline (%) (max: 700 μL/s = 42000 μL/min)
    lower_bound_perc_flows=(0.040*60-flowrates(1))/flowrates(1)*100;     % Max allowable pump flow rate decrease from baseline (%) (min: 0.040 μL/min = 2.4 μL/min)


    %% --- Dynamic Scenario Setup (Setpoints & Disturbances) ---

    % Simulation Timing Parameters
    T_sim_end=1440;                 % Simulation Stop Time [min]
    D_sp_initial=50;                % Initial Setpoint [nm]
    t_step1=480;                    % Time of 1st Setpoint Change [min]
    D_sp_step1=75;                  % Target Diameter at 1st Change [nm]
    t_step2=960;                    % Time of 2nd Setpoint Change [min]
    D_sp_step2=60;                  % Target Diameter at 2nd Change [nm]

    % Generate the dynamic setpoint vector
    t_sp=0:Ts:T_sim_end;                                  % Time vector for D_sp
    D_sp_values=D_sp_initial*ones(length(t_sp), 1);       % Initialization
    D_sp_values(t_sp>=t_step1)=D_sp_step1;                % First step change
    D_sp_values(t_sp>=t_step2)=D_sp_step2;                % Second step change
    D_sp_timeseries=timeseries(D_sp_values, t_sp);        % Create timeseries object for Simulink

    % 1. AgNO3 Pulse (RAMP -> S-Curve Modeling Axial Dispersion at the 1st Setpoint)
    t_dist_Ag=180;                  % Start Time for AgNO3 Drift (Ramp) [min]
    duration_ramp=60;               % Duration of AgNO3 Drift (Ramp) [min]
    perc_Ag=20;                     % Max Magnitude of AgNO3 Ramp [% of SS]
    t_mid_Ag=t_dist_Ag+duration_ramp/2;
    spread_Ag=duration_ramp/4;
    C_Ag_vec=concentrations(1)*(1+(perc_Ag/100)*0.5*(1+erf((t_sp(:)-t_mid_Ag)/spread_Ag)));   % concentrations(1): AgNO3 concentration at SS
    C_Ag_ts=timeseries(C_Ag_vec, t_sp);

    % 2. Sodium Citrate Pulse (STEP -> Sudden Actuator/Feed Fault at the 2nd Setpoint)
    t_dist_SC=660;                                        % Start Time for Sodium Citrate Fault (Step) [min]
    duration_step=120;                                    % Duration of Sodium Citrate Fault (Step) [min]
    perc_SC=-15;                                          % Magnitude of Sodium Citrate Step [% of SS]
    C_SC_dist=concentrations(6)*(1+perc_SC/100);          % concentrations(6): SC concentration at SS
    C_SC_vec=concentrations(6)*ones(length(t_sp), 1);
    C_SC_vec(t_sp>=t_dist_SC & t_sp<=(t_dist_SC+duration_step))=C_SC_dist;
    C_SC_ts=timeseries(C_SC_vec, t_sp);

    % 3. Tannic Acid Pulse (Discrete Symmetric Oscillations at the 3rd Setpoint)
    t_dist_TA=1080;                                       % Start Time for Tannic Acid Oscillation [min]
    T_period_TA=30;                                       % Period of Tannic Acid Oscillation [min]
    perc_TA=18;                                           % Max Amplitude of Tannic Acid Oscillation [% of SS]
    duration_sine=7*T_period_TA;
    C_TA_vec=concentrations(7)*ones(length(t_sp), 1);     % concentrations(7): TA concentration at SS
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

    % Push all local variables into worker Base Workspace to mirror NSGA-II parsim behavior
    assignin('base', 'D_sp_timeseries', D_sp_timeseries);
    assignin('base', 'C_Ag_ts', C_Ag_ts);
    assignin('base', 'C_SC_ts', C_SC_ts);
    assignin('base', 'C_TA_ts', C_TA_ts);
    assignin('base', 'Ts', Ts);
    assignin('base', 'mwAg', mwAg);
    assignin('base', 'mwAgNO3', mwAgNO3);
    assignin('base', 'dens', dens);
    assignin('base', 'dens_w', dens_w);
    assignin('base', 'kv', kv);
    assignin('base', 'W1', W1);
    assignin('base', 'W2', W2);
    assignin('base', 'P', P);
    assignin('base', 'C', C);
    assignin('base', 'perc_bound_Lmean', perc_bound_Lmean);
    assignin('base', 'upper_bound_perc_flows', upper_bound_perc_flows);
    assignin('base', 'lower_bound_perc_flows', lower_bound_perc_flows);

    % Push active variables to worker Base Workspace for S-functions and blocks
    assignin('base', 'Q', q1);
    assignin('base', 'R', R_mat);
    assignin('base', 'r1', r_vals(1));
    assignin('base', 'r2', r_vals(2));
    assignin('base', 'r3', r_vals(3));
    assignin('base', 'r4', r_vals(4));
    assignin('base', 'r5', r_vals(5));
    assignin('base', 'r6', r_vals(6));


    %% --- Simulink Execution Setup ---

    % Prepare SimulationInput Array using Accelerator mode
    simIn=Simulink.SimulationInput('Closed_Loop');
    simIn=simIn.setModelParameter('StopTime', num2str(T_sim_end));
    simIn=simIn.setModelParameter('SimulationMode', 'accelerator');
    simIn=simIn.setModelParameter('MinStep', '1e-4');

    % Double Injection: Passing Model Dependencies via setVariable
    simIn=simIn.setVariable('Q', q1, 'Workspace', 'Closed_Loop');
    simIn=simIn.setVariable('R', R_mat, 'Workspace', 'Closed_Loop');
    simIn=simIn.setVariable('r1', r_vals(1));
    simIn=simIn.setVariable('r2', r_vals(2));
    simIn=simIn.setVariable('r3', r_vals(3));
    simIn=simIn.setVariable('r4', r_vals(4));
    simIn=simIn.setVariable('r5', r_vals(5));
    simIn=simIn.setVariable('r6', r_vals(6));
    simIn=simIn.setVariable('perc_bound_Lmean', perc_bound_Lmean);
    simIn=simIn.setVariable('upper_bound_perc_flows', upper_bound_perc_flows);
    simIn=simIn.setVariable('lower_bound_perc_flows', lower_bound_perc_flows);
    simIn=simIn.setVariable('Ts', Ts);
    simIn=simIn.setVariable('D_sp_timeseries', D_sp_timeseries);
    simIn=simIn.setVariable('C_Ag_ts', C_Ag_ts);
    simIn=simIn.setVariable('C_SC_ts', C_SC_ts);
    simIn=simIn.setVariable('C_TA_ts', C_TA_ts);

    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r1', 'Value', num2str(r_vals(1)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r2', 'Value', num2str(r_vals(2)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r3', 'Value', num2str(r_vals(3)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r4', 'Value', num2str(r_vals(4)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r5', 'Value', num2str(r_vals(5)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/r6', 'Value', num2str(r_vals(6)));
    simIn=simIn.setBlockParameter('Closed_Loop/DMC Parameters/q1', 'Value', num2str(q1));


    %% --- Execute Simulation & Calculate SSbD Performance Metrics ---

    try
        curr_out=sim(simIn);
        exec_time_sec=curr_out.SimulationMetadata.TimingInfo.ExecutionElapsedWallTime;

        if ~isempty(curr_out.ErrorMessage)
            error('Simulink Internal Error: %s', curr_out.ErrorMessage);
        end

        t_Di=curr_out.logsout.getElement('Lmean').Values.Time;                  % Time vector for AgNP mean diameter
        Di_data=curr_out.logsout.getElement('Lmean').Values.Data;               % Mean diameter of AgNPs (nm)

        if t_Di(end)<T_sim_end
            is_admissible=0;
            Lost_Volume_mL=NaN;
            Lost_Product_ug=NaN;
            Energy_J=NaN;
            CO2_g=NaN;
            Total_Waste_g=NaN;
            Total_Product_mg=NaN;
            E_factor_dimless=NaN;
            E_factor_kg_mg=NaN;
            fitness=[1e6, 1e6, 1e6];
        else
            D_sp_data=curr_out.logsout.getElement('D_sp').Values.Data;
            t_M3=curr_out.logsout.getElement('M3').Values.Time;                     % Time vector for 3rd Moment
            M3_data=curr_out.logsout.getElement('M3').Values.Data;                  % 3rd Moment (nm^3/L)
            t_flows=curr_out.logsout.getElement('Flows').Values.Time;               % Time vector for volumetric flows
            flows_data=curr_out.logsout.getElement('Flows').Values.Data;            % Volumetric flows (μL/min)
            flows_data=reshape(flows_data, 6, [])';                                 % Reshape flow data to [TimeSteps x Pumps]
            Vout_data=sum(flows_data, 2);                                           % Total outlet volumetric flow (μL/min)

            % Dynamic Diameter Acceptance Bounds
            tol_percent=1;                                                          % Relative Tolerance Bound for Product Quality [%]
            D_sp_tol=tol_percent/100;                                               % Convert percentage to decimal
            D_upper=(1+D_sp_tol)*D_sp_data;                                         % Upper tolerance limit (off-spec threshold)
            D_lower=(1-D_sp_tol)*D_sp_data;                                         % Lower tolerance limit (off-spec threshold)

            % Off-Spec Product Loss Calculation
            N=length(t_Di);                                                         % Number of time steps (-)
            lost_vol_curr=zeros(N, 1);                                              % Instantaneous lost volume (μL/min)
            lost_mass_curr=zeros(N, 1);                                             % Instantaneous lost mass (g/min)
            M3_scaling_factor=1e+20/1e+18;                                          % Scaling factor derived from MOM_Model dimensional analysis and M3 scaling in Simulink

            for k=1:N   % k: time index
                if Di_data(k)>D_upper(k) || Di_data(k)<D_lower(k)
                    lost_vol_curr(k)=Vout_data(k);                                             % Lost volumetric flow of AgNO3 solution (μL/min)

                    % Unit Conversion: (g/cm^3)*(-)*(nm^3/L)*(1e-21 cm^3/nm^3)=g/L
                    CB_mass_lost=dens*kv*M3_data(k)/M3_scaling_factor*(mwAg/mwAgNO3)*1e-21;    % Mass Concentration of AgNPs (g/L)

                    % Unit Conversion: (g/L)*(μL/min)*(1e-6 L/μL)=g/min
                    lost_mass_curr(k)=CB_mass_lost*Vout_data(k)*1e-6;                          % Lost mass flow (g/min)
                end
            end

            % Integrals of Lost Product (3rd optimization objective, f3)
            Lost_Volume_uL=simpson_13_engine(t_Di, lost_vol_curr);                      % Total Lost volume of Ag solution (μL)
            Lost_Product_g=simpson_13_engine(t_Di, lost_mass_curr);                     % Total lost product (AgNPs) mass (g)
            Lost_Volume_mL=Lost_Volume_uL/1000;                                         % Total Lost volume (mL)
            Lost_Product_ug=Lost_Product_g*1e6;                                         % Total lost product mass (μg)

            % Integral of Flow Rates & Energy Evaluation based on milliGAT Specs
            % Typical Power: 24V*1.4A=33.6 W or J/sec | Standard/Max Flow Rate: 700 μL/sec
            Total_Flow_Net=0;
            for p=1:6
                flow_diff=flows_data(:, p)-flowrates(p);                                % Flow rate deviation from baseline (μL/min)
                Total_Flow_Net=Total_Flow_Net+simpson_13_engine(t_flows, flow_diff);    % Total net volume deviation across all pumps (μL)
            end

            spec_energy=33.6/700;                                                       % Specific Energy Factor (J/μL)
            Energy_J=Total_Flow_Net*spec_energy;                                        % Net energy deviation relative to baseline (J)

            % Carbon Footprint based on eCFR Title 40 Part 98 (EPA Guidelines) (1st optimization objective, f1)
            % Default CO2 Emission Factor (EF) for Natural Gas: 53.06 kg CO2/mmBtu (Weighted U.S. Average)
            % Conversion: 1 mmBtu = 1,055,055,852.62 Joules
            EF_EPA=53.06/1055055852.62;                                                 % Emission factor (kgCO2/J)
            CO2_emissions_kg=Energy_J*EF_EPA;                                           % Total CO2 emissions deviation (kg)
            CO2_g=CO2_emissions_kg*1000;                                                % Total CO2 emissions deviation (g)

            % E-factor Evaluation (2nd optimization objective, f2)
            % 1. Calculate Total Mass In (Assumption: Dilute solution density approx. equal to water)
            total_mass_in_flow=Vout_data*dens_w*1e-6;                                   % Total mass flow in (g/min) (Conversion: (μL/min)*(g/L)*(1e-6 L/μL)=g/min)
            Total_Mass_In_g=simpson_13_engine(t_Di, total_mass_in_flow);                % Total mass in (g)

            % 2. Product Mass Calculation
            Ag_mass_conc_all=dens*kv*M3_data/M3_scaling_factor*(mwAg/mwAgNO3)*1e-21;    % Mass concentration of AgNPs (g/L)
            Ag_mass_flow_all=Ag_mass_conc_all.*Vout_data*1e-6;                          % Mass flow of AgNPs (g/min)

            % 3. E-factor Calculation
            Total_Product_Mass_g=simpson_13_engine(t_Di, Ag_mass_flow_all);             % Total product mass (g)
            Total_Product_mg=Total_Product_Mass_g*1e3;                                  % Total product mass (mg)
            Total_Waste_g=Total_Mass_In_g-Total_Product_Mass_g;                         % Total waste mass (g)
            E_factor_dimless=Total_Waste_g/Total_Product_Mass_g;                        % Dimensionless E-factor (-)
            E_factor_kg_mg=E_factor_dimless*1e-6;                                       % Scaled E-factor (kg_waste/mg_product)

            % Automated Admissibility & Tracking Check
            window=30;
            idx_check1=(t_Di>=(t_step1-window) & t_Di<=t_step1);
            idx_check2=(t_Di>=(t_step2-window) & t_Di<=t_step2);
            idx_check3=(t_Di>=(T_sim_end-window) & t_Di<=T_sim_end);
            error1=max(abs(Di_data(idx_check1)-D_sp_initial)/D_sp_initial)*100;
            error2=max(abs(Di_data(idx_check2)-D_sp_step1)/D_sp_step1)*100;
            error3=max(abs(Di_data(idx_check3)-D_sp_step2)/D_sp_step2)*100;
            is_admissible=(error1<=tol_percent & error2<=tol_percent & error3<=tol_percent);

            fitness=[CO2_g, E_factor_kg_mg, Lost_Product_ug];
        end

    catch ME
        is_admissible=0;
        Lost_Volume_mL=NaN;
        Lost_Product_ug=NaN;
        Energy_J=NaN;
        CO2_g=NaN;
        Total_Waste_g=NaN;
        Total_Product_mg=NaN;
        E_factor_dimless=NaN;
        E_factor_kg_mg=NaN;
        exec_time_sec=0;
        fitness=[1e6, 1e6, 1e6];
    end

    % Construct full 17-element raw physical metrics vector
    current_results=[q1, r_vals(1), r_vals(2), r_vals(3), r_vals(4), r_vals(5), r_vals(6), Lost_Volume_mL, Lost_Product_ug, Energy_J, CO2_g, Total_Waste_g, Total_Product_mg, E_factor_dimless, E_factor_kg_mg, (exec_time_sec/60), double(is_admissible)];

    % Safely stream results if a valid DataQueue is provided
    if ~isempty(dq)
        send(dq, current_results);
    end

    % Stream output row directly to active terminal
    fprintf('[%s] Q=%.4f, r=[%.4f, %.4f, %.4f, %.4f, %.4f, %.4f], CO2=%.4f g, E-factor=%.2f kg/mg, LP=%.2f ug\n', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), q1, r_vals(1), r_vals(2), r_vals(3), r_vals(4), r_vals(5), r_vals(6), CO2_g, E_factor_kg_mg, Lost_Product_ug);
end


%% --- LOCAL FUNCTION: Composite Simpson's 1/3 Integration Rule ---
function I=simpson_13_engine(x, y)
    h=x(2)-x(1);                                                        % Step size (sampling interval)
    n=length(y);                                                        % Number of data points
    if mod(n, 2)==1                                                     % Odd number of points (even intervals): Simpson's 1/3 rule is directly applicable
        I=h/3*(y(1)+4*sum(y(2:2:end-1))+2*sum(y(3:2:end-2))+y(end));    % Composite Simpson's 1/3 Rule
    else                                                                % Even number of points (odd intervals): Hybrid Simpson's 1/3 and Trapezoidal rule
        I=h/3*(y(1)+4*sum(y(2:2:end-2))+2*sum(y(3:2:end-3))+y(end-1));  % Simpson's rule up to the (n-1)th point
        I=I+(h/2)*(y(end-1)+y(end));                                    % Trapezoidal rule for final residual interval
    end
end