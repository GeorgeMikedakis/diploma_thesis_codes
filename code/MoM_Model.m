function [Y,Vo] = PFR_MOM_dynamic(Input,y0,ts)

    % Concentrations Vector
    Concentrations=[Input(1),Input(2),Input(3),Input(4),Input(5),Input(6),Input(7)]; 
    % Entry 1: A concentration at inlet of PFR #1
    % Entry 2: A concentration at inlet of PFR #2
    % Entry 3: A concentration at inlet of PFR #3
    % Entry 4: A concentration at inlet of PFR #4
    % Entry 5: A concentration at inlet of PFR #5
    % Entry 6: SC concentration at inlet of PFR #1
    % Entry 7: TA concentration at inlet of PFR #1
 
    % Flow Rates Vector
    FlowRates=[Input(8),Input(9),Input(10),Input(11),Input(12),Input(13)];
    % Entry 1: Flow Rate of AgNO3 at inlet of PFR #1
    % Entry 2: Flow Rate of AgNO3 at inlet of PFR #2
    % Entry 3: Flow Rate of AgNO3 at inlet of PFR #3
    % Entry 4: Flow Rate of AgNO3 at inlet of PFR #4
    % Entry 5: Flow Rate of AgNO3 at inlet of PFR #5
    % Entry 6: Flow Rate of SC and TA mixture at inlet of PFR #1


    CumFlowRates = cumsum([FlowRates(1) + FlowRates(6)  FlowRates(2:5)]);  % cumulative flow rates

    %fprintf('<strong>MOMENTS Model Called</strong>\n')
 %% System parameters
    Lr = 1000; % Length of a single reactor (mm)
    D = 3.175; % Diameter of the reactor (internal)  (mm)
    V_pfr = Lr*(pi*D^2)/4 ; % Volume of the PFR reactor (mm^3)
    NR = 5; %number of reactors in series
    TotalVolume = NR*V_pfr; % cumulative volume of the NR reactors

    if ~exist('ts','var') 
        Residence_Time = 2*sum(V_pfr./CumFlowRates); % residence time
    else
        Residence_Time=ts;
    end

    %Temperature
    Temp = Input(14)+273.15;


    % Fitting Parameters pased from TSEMO_RESULTS_evals_4_NoD_200_2023-03-12-02-08-33.mat
    %% Constants
    %  k_min  =   1.0e+02 * [0.000005033037075   0.000071565627786   5.120498054156269];
    %  Ea_min =   1.0e+05 * [0.985565813172636   1.216171392258584   0.909484342461336];

    k_min  =   [1.195208428091954e-04     1.014652520251378e-03     2.427181855373665e+01];
    Ea_min =   [3.167543146465114e+05     4.755588274369223e+05     5.462043290467501e+05];
    
        x(1)=k_min(1); % k01: kinetic constant for nucleation rate
        x(2)=k_min(2); % k02: diameter dependence term for growth rate
        x(3)=k_min(3); % k03: growth rate
    
        x(4)=Ea_min(1); % activation energy for nucleation
        x(5)=Ea_min(2); % activation energy for diameter dependent growth rate term
        x(6)=Ea_min(3); % activation energy for growth rate

    if ~exist('y0','var')     
        [Y,Vo] =moments_evol(x,Concentrations,FlowRates,Temp, TotalVolume, Residence_Time); 
    else
        [Y,Vo] =moments_evol(x,Concentrations,FlowRates,Temp, TotalVolume, Residence_Time,y0); 
    end
    
   
end 
 

%% MOMENTS EVALAUATION
%++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
function [Y,Vo] =moments_evol(x,Concentrations,FlowRates,Temp, TotalVolume, Residence_Time, y0);


% load Total_Volume

if ~exist('y0','var') 
% Initial Condition
y0=zeros(7*505,1); % the boundary conditions are treated within the pfr_simulation script
i=1:505;
y0(7*(i-1)+2)=Concentrations(6); % Csc concentration
y0(7*(i-1)+3)=Concentrations(7); % Cta concentration
end

% Time span - 2 time residence time
% tspan = 2*TotalVolume/(sum(FlowRates));
tspan = Residence_Time;


[Y,Vo] = pfr_simulation_moments_growth(Concentrations,FlowRates,Temp,tspan,y0,x);



%% PFR SIMULATION
%++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
    function [Y,Vout] = pfr_simulation_moments_growth(Concentrations,FlowRates,Temp,trep,Y0,x)
        %% Initialize problem
        % Feed concentration of A
        Ca_bc1 = Concentrations(1);  % Feed conc. input of PFR #1
        Ca_bc2 = Concentrations(2);  % Feed conc. input of PFR #2
        Ca_bc3 = Concentrations(3);  % Feed conc. input of PFR #3
        Ca_bc4 = Concentrations(4);  % Feed conc. input of PFR #4
        Ca_bc5 = Concentrations(5);  % Feed conc. input of PFR #5

        % Concentration of SC at the inlet
        Csc = Concentrations(6);
        % Concentration of TA at the inlet
        Cta = Concentrations(7);

        % Volumetric Flow rates
        % Volumetric flow (mm^3/min) of the AgNO3 solution to PFR #1
        vo_AgNO3_1 = FlowRates(1);
        % Volumetric flow (mm^3/min) of the AgNO3 solution to PFR #2
        vo_AgNO3_2 = FlowRates(2);
        % Volumetric flow (mm^3/min) of the AgNO3 solution to PFR #3
        vo_AgNO3_3 = FlowRates(3);
        % Volumetric flow (mm^3/min) of the AgNO3 solution to PFR #4
        vo_AgNO3_4 = FlowRates(4);
        % Volumetric flow (mm^3/min) of the AgNO3 solution to PFR #5
        vo_AgNO3_5 = FlowRates(5);
        % Volumetric flow (mm^3/min) of the SC and TA solution to the first reactor
        vo_sc_ta = FlowRates(6);


        %% Initial values (boundary conditions)
        CA_bc0 = Ca_bc1; % the feed concentration of A CA(i-1)
        CB_bc = 0;       % the feed concentration of B CB(i-1)
        Diam_bc = 0;
        vo = vo_sc_ta + vo_AgNO3_1;

        %% Mass balances of A, B, SC and TA: inlet of PFR #1
        CA_bc = CA_bc0*vo_AgNO3_1/vo;
        CB_bc = 0;    % zero anyway
        Csc   = Csc*vo_sc_ta/vo;
        Cta   = Cta*vo_sc_ta/vo;



        %% System parameters

        Lr = 1000; % Length of a single reactor (mm)
        D = 3.175; % Diameter of the reactor (internal)  (mm)
        V_pfr = Lr*(pi*D^2)/4 ; % Volume of the PFR reactor (mm^3)
        NR = 5; %number of reactors in series
        Volume = NR*V_pfr; % cumulative volume of the NR reactors   ****

        N_int_1R = 101; % number of nodes for each reactor
        N_int = NR*N_int_1R; % number of total nodes

        Vr = V_pfr/(N_int_1R-1); % Volume of each CSTR/interval reactor (mm^3)


        %% Kinetic expression
        % dCAi   =   -vo*(CA(i) - CA0(i-1))/dv   -   k1*CA(i) - k2*CA(i)*CB(i)
        % dCBi   =   -vo*(CB(i) - CB0(i-1))/dv  +   k1*CA(i) + k2*CA(i)*CB(i)
        % dDi/dt   =  -vo*(D(i) - D(i-1))/dv         +  k3*CA(i)*CB(i)*Csc^nsc*Cta^nta

        % k1 = ko1*exp(-Ea1/(R*T))
        % k2 = ko2*exp(-Ea2/(R*T))
        % k3 = k03*exp(-Ea3/(R*T))

        %% Constants
        k01                 =       x(1);
        k02                 =       x(2);
        k03                 =       x(3);

        nsc = -1;
        nta = -1;
        NA = 6.022*10^23; % Avogadro number

        %% Activation Energies
        Ea1                 =  x(4);
        Ea2                 =  x(5);
        Ea3                 =  x(6);

        R = 8.31432e3 ; % Ideal gas constant J/(K*kmol)


        T = Temp;                   % *****dv

        k1 = k01*exp(-Ea1/(R*T));  %kintaic factor for A --> B  *****
        k2 = k02*exp(-Ea2/(R*T));  %kintaic factor for B + A --> B *****
        k3 = k03*exp(-Ea3/(R*T));  % kintaic factor for diameter growth *****
        % k1=5e-3;
        % k2=7e-3;
        % k3=5e2;
        %% Density of particles and shape factor
        dens=10.5; %g/cm^3
        kv=1;
        mwAg=107.8682;  % g/mol
        mwAgNO3=169.87; % g/mol
        %% Solution parameters
        N = N_int; % the number of nodes each reactor is partitioned  ****

        deltaV = Vr; % the differential volume



        %% Initialize Vector
        y0=Y0;
        y0(1)=CA_bc; y0(2)=Csc; y0(3)=Cta; %y0(4)=0; y0(5)=0; y0(6)=0; y0(7)=0;
        %% Time interval
        %tspan=[0,trep/2,trep];
        tspan=[0,trep];
        % DAE system
        M=eye(7*N);
        M(1,1)=0; M(2,2)=0; M(3,3)=0; M(4,4)=0; M(5,5)=0; M(6,6)=0; M(7,7)=0;

        %% Call the ode solver
        opts=odeset('Mass',sparse(M),'Jacobian',@(t,y) ajac_rhs(t,y,deltaV,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3),'RelTol',1e-12,'AbsTol',1e-15);
        %opts=odeset('Jacobian',@(t,y) ajac_rhs(t,y,deltaV,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3));
        [t,y]=ode15s(@(t,y) rhs(t,y,deltaV,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3), tspan, y0,opts);

        Y=y(end,:)';
        [dydt,Vout]=rhs(t(end),y(end,:),deltaV,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3);

    end
%%
    function [dydt,Vout]=rhs(t,y,dv,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3)

        % dCAi   =   -vo*(CA(i) - CA0(i-1))/dv   -   k1*CA(i) - k2*CA(i)*CB(i)
% dCBi   =   -vo*(CB(i) - CB0(i-1))/dv  +   k1*CA(i) + k2*CA(i)*CB(i)
% dDi/dt   =  -vo*(D(i) - D(i-1))/dv         +  k3*CA(i)*CB(i)*Csc^nsc*Cta^nta
% dCsc/dt   =  -vo*(Csc(i) - Csc(i-1))/dv
% dCta/dt   =  -vo*(Cta(i) - Cta(i-1))/dv

dydt=zeros(length(y),1); 

N=length(y)/7; % Number of total nodes
Nreac = N/5; % Number of nodes in each reactor
% First PFR
% Boundary condition - node 1
vo=vo_AgNO3_1+vo_sc_ta;
i=1; 
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 

dydt(1)=y(iCA)-Ca_bc1*vo_AgNO3_1/vo;
dydt(2)=y(iSC)-Csc;
dydt(3)=y(iTA)-Cta;
dydt(4)=y(iM0)-0; 
dydt(5)=y(iM1)-0; 
dydt(6)=y(iM2)-0; 
dydt(7)=y(iM3)-0; 

% nodes 2-->Nreac
i=2:Nreac; 
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 

%G0=k3*1e23/NA*y(iM0).*y(iCA).*y(iTA).^nta.*y(iSC).^nsc
%G0=k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc
ri=y(iCA).*y(iTA).^nta.*y(iSC).^nsc;
dydt(iCA)= -vo*(y(iCA)-y(iCA-7))/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)); 
dydt(iSC)= -vo*(y(iSC)-y(iSC-7))/dv;
dydt(iTA)= -vo*(y(iTA)-y(iTA-7))/dv;
dydt(iM0)= -vo*(y(iM0)-y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -vo*(y(iM1)-y(iM1-7))/dv+k3*ri.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -vo*(y(iM2)-y(iM2-7))/dv+2*k3*ri.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -vo*(y(iM3)-y(iM3-7))/dv+3*k3*ri.*(y(iM2)+k2*y(iM3));



% 2nd PFR
i=Nreac+1; % Entrance of second PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 
voe=vo+vo_AgNO3_2; 
vow=vo; 
dydt(iCA) = -(voe*y(iCA)-vow*y(iCA-7)-vo_AgNO3_2*Ca_bc2)/dv - dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)); 
dydt(iSC)= -(voe*y(iSC)-vow*y(iSC-7))/dv;
dydt(iTA)= -(voe*y(iTA)-vow*y(iTA-7))/dv;
dydt(iM0)= -(voe*y(iM0)-vow*y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -(voe*y(iM1)-vow*y(iM1-7))/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -(voe*y(iM2)-vow*y(iM2-7))/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -(voe*y(iM3)-vow*y(iM3-7))/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
vo = voe; % new volumetric flow rate

i=(Nreac+2):2*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 
ri=y(iCA).*y(iTA).^nta.*y(iSC).^nsc;
dydt(iCA) = -vo*(y(iCA)-y(iCA-7))/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3));; 
dydt(iSC) = -vo*(y(iSC)-y(iSC-7))/dv;
dydt(iTA) = -vo*(y(iTA)-y(iTA-7))/dv;
dydt(iM0)= -vo*(y(iM0)-y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -vo*(y(iM1)-y(iM1-7))/dv+k3*ri.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -vo*(y(iM2)-y(iM2-7))/dv+2*k3*ri.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -vo*(y(iM3)-y(iM3-7))/dv+3*k3*ri.*(y(iM2)+k2*y(iM3));

% 3rd PFR
i=2*Nreac+1; % Entrance of third PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_3; 
vow=vo;
dydt(iCA) = -(voe*y(iCA)-vow*y(iCA-7)-vo_AgNO3_3*Ca_bc3)/dv - dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
dydt(iSC) = -(voe*y(iSC)-vow*y(iSC-7))/dv;
dydt(iTA) = -(voe*y(iTA)-vow*y(iTA-7))/dv;
dydt(iM0)= -(voe*y(iM0)-vow*y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -(voe*y(iM1)-vow*y(iM1-7))/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -(voe*y(iM2)-vow*y(iM2-7))/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -(voe*y(iM3)-vow*y(iM3-7))/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
vo = voe; % new volumetric flow rate

i=(2*Nreac+2):3*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
ri=y(iCA).*y(iTA).^nta.*y(iSC).^nsc;
dydt(iCA) = -vo*(y(iCA)-y(iCA-7))/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3));
dydt(iSC)= -vo*(y(iSC)-y(iSC-7))/dv;
dydt(iTA)= -vo*(y(iTA)-y(iTA-7))/dv;
dydt(iM0)= -vo*(y(iM0)-y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -vo*(y(iM1)-y(iM1-7))/dv+k3*ri.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -vo*(y(iM2)-y(iM2-7))/dv+2*k3*ri.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -vo*(y(iM3)-y(iM3-7))/dv+3*k3*ri.*(y(iM2)+k2*y(iM3));

% 4th PFR
i=3*Nreac+1; % Entrance of third PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_4; 
vow=vo;
dydt(iCA) = -(voe*y(iCA)-vow*y(iCA-7)-vo_AgNO3_4*Ca_bc4)/dv- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
dydt(iSC) = -(voe*y(iSC)-vow*y(iSC-7))/dv;
dydt(iTA) = -(voe*y(iTA)-vow*y(iTA-7))/dv;
dydt(iM0)= -(voe*y(iM0)-vow*y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -(voe*y(iM1)-vow*y(iM1-7))/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -(voe*y(iM2)-vow*y(iM2-7))/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -(voe*y(iM3)-vow*y(iM3-7))/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
vo = voe; % new volumetric flow rate

i=(3*Nreac+2):4*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
ri=y(iCA).*y(iTA).^nta.*y(iSC).^nsc;
dydt(iCA) = -vo*(y(iCA)-y(iCA-7))/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3));
dydt(iSC)= -vo*(y(iSC)-y(iSC-7))/dv;
dydt(iTA)= -vo*(y(iTA)-y(iTA-7))/dv;
dydt(iM0)= -vo*(y(iM0)-y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -vo*(y(iM1)-y(iM1-7))/dv+k3*ri.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -vo*(y(iM2)-y(iM2-7))/dv+2*k3*ri.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -vo*(y(iM3)-y(iM3-7))/dv+3*k3*ri.*(y(iM2)+k2*y(iM3));

% 5th PFR
i=4*Nreac+1; % Entrance of fourth PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_5; 
vow=vo;
dydt(iCA) = -(voe*y(iCA)-vow*y(iCA-7)-vo_AgNO3_5*Ca_bc5)/dv - dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)); 
dydt(iSC) = -(voe*y(iSC)-vow*y(iSC-7))/dv;
dydt(iTA) = -(voe*y(iTA)-vow*y(iTA-7))/dv;
dydt(iM0)= -(voe*y(iM0)-vow*y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -(voe*y(iM1)-vow*y(iM1-7))/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -(voe*y(iM2)-vow*y(iM2-7))/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -(voe*y(iM3)-vow*y(iM3-7))/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3));
vo = voe; % new volumetric flow rate

i=(4*Nreac+2):5*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
ri=y(iCA).*y(iTA).^nta.*y(iSC).^nsc;
dydt(iCA) = -vo*(y(iCA)-y(iCA-7))/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)); 
dydt(iSC)= -vo*(y(iSC)-y(iSC-7))/dv;
dydt(iTA)= -vo*(y(iTA)-y(iTA-7))/dv;
dydt(iM0)= -vo*(y(iM0)-y(iM0-7))/dv+k1*y(iCA)*1;
dydt(iM1)= -vo*(y(iM1)-y(iM1-7))/dv+k3*ri.*(y(iM0)+k2*y(iM1));
dydt(iM2)= -vo*(y(iM2)-y(iM2-7))/dv+2*k3*ri.*(y(iM1)+k2*y(iM2));
dydt(iM3)= -vo*(y(iM3)-y(iM3-7))/dv+3*k3*ri.*(y(iM2)+k2*y(iM3));

Vout = vo; 
    end

    function ajac=ajac_rhs(t,y,dv,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3)
%ajac_rhs(t,y,dv,k1,k2,k3,dens,kv,Csc,nsc,Cta,nta,Ca_bc1,Ca_bc2,Ca_bc3,Ca_bc4,Ca_bc5,vo_sc_ta,vo_AgNO3_1,vo_AgNO3_2,vo_AgNO3_3,vo_AgNO3_4,vo_AgNO3_5,NA,mwAg,mwAgNO3)
% dCAi   =   -vo*(CA(i) - CA0(i-1))/dv   -   k1*CA(i) - k2*CA(i)*CB(i)
% dCBi   =   -vo*(CB(i) - CB0(i-1))/dv  +   k1*CA(i) + k2*CA(i)*CB(i)
% dDi/dt   =  -vo*(D(i) - D(i-1))/dv         +  k3*CA(i)*CB(i)*Csc^nsc*Cta^nta
% dCsc/dt   =  -vo*(Csc(i) - Csc(i-1))/dv
% dCta/dt   =  -vo*(Cta(i) - Cta(i-1))/dv

np=length(y); 
ajac=sparse(np,np); 

Nreac = (np/7)/5; % Number of nodes in each reactor
% First PFR
% Boundary condition - node 1
vo=vo_AgNO3_1+vo_sc_ta;
i=1; 
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 
ajac=ajac+sparse(iCA,iCA,1,np,np); 
ajac=ajac+sparse(iSC,iSC,1,np,np);
ajac=ajac+sparse(iTA,iTA,1,np,np);
ajac=ajac+sparse(iM0,iM0,1,np,np);
ajac=ajac+sparse(iM1,iM1,1,np,np);
ajac=ajac+sparse(iM2,iM2,1,np,np);
ajac=ajac+sparse(iM3,iM3,1,np,np);

% nodes 2-->Nreac
i=2:Nreac; 
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 

ri=y(iTA).^nta.*y(iSC).^nsc;
ri1=y(iCA).*ri;

ri2=ri1.*(y(iM2)+k2*y(iM3));
ri3=ri1.*(y(iM0)+k2*y(iM1));
ri4=ri1.*(y(iM1)+k2*y(iM2));

ajac=ajac+sparse(iCA,iCA-7,vo/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-vo/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*ri1,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*ri1*k2,np,np);

ajac=ajac+sparse(iSC,iSC-7,vo/dv,np,np); 
ajac=ajac+sparse(iSC,iSC,-vo/dv,np,np); 

ajac=ajac+sparse(iTA,iTA-7,vo/dv,np,np); 
ajac=ajac+sparse(iTA,iTA,-vo/dv,np,np); 

ajac=ajac+sparse(iM0,iM0-7,vo/dv,np,np); 
ajac=ajac+sparse(iM0,iM0,-vo/dv,np,np); 
ajac=ajac+sparse(iM0,iCA,k1*1,np,np); 

ajac=ajac+sparse(iM1,iM1-7,vo/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-vo/dv+k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*ri.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*ri1,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*nsc*ri3./y(iSC),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*nta*ri3./y(iTA),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vo/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-vo/dv+2*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*ri.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*nsc*ri4./y(iSC),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*nta*ri4./y(iTA),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*ri1,np,np);

ajac=ajac+sparse(iM3,iM3-7,vo/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-vo/dv+3*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*ri1,np,np);



% 2nd PFR
i=Nreac+1; % Entrance of second PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1; 
voe=vo+vo_AgNO3_2; 
vow=vo; 

ajac=ajac+sparse(iCA,iCA-7,vow/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-voe/dv - dens*kv*3/mwAgNO3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np);

ajac=ajac+sparse(iSC,iSC-7,vow/dv,np,np); 
ajac=ajac+sparse(iSC,iSC,-voe/dv,np,np); 

ajac=ajac+sparse(iTA,iTA-7,vow/dv,np,np); 
ajac=ajac+sparse(iTA,iTA,-voe/dv,np,np);

ajac=ajac+sparse(iM0,iM0-7,vow/dv,np,np); 
ajac=ajac+sparse(iM0,iM0,-voe/dv,np,np); 
ajac=ajac+sparse(iM0,iCA,k1*1,np,np); 

ajac=ajac+sparse(iM1,iM1-7,vow/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-voe/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vow/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-voe/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

ajac=ajac+sparse(iM3,iM3-7,vow/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-voe/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

vo = voe; % new volumetric flow rate

i=(Nreac+2):2*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;

ri=y(iTA).^nta.*y(iSC).^nsc;
ri1=y(iCA).*ri;

ri2=ri1.*(y(iM2)+k2*y(iM3));
ri3=ri1.*(y(iM0)+k2*y(iM1));
ri4=ri1.*(y(iM1)+k2*y(iM2));

ajac=ajac+sparse(iCA,iCA-7,vo/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-vo/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*ri1,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*ri1*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vo/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-vo/dv+k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*ri.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*ri1,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*nsc*ri3./y(iSC),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*nta*ri3./y(iTA),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vo/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-vo/dv+2*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*ri.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*nsc*ri4./y(iSC),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*nta*ri4./y(iTA),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*ri1,np,np);

ajac=ajac+sparse(iM3,iM3-7,vo/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-vo/dv+3*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*ri1,np,np);

% 3rd PFR
i=2*Nreac+1; % Entrance of third PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_3; 
vow=vo;

ajac=ajac+sparse(iCA,iCA-7,vow/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-voe/dv - dens*kv*3/mwAgNO3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vow/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-voe/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vow/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-voe/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

ajac=ajac+sparse(iM3,iM3-7,vow/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-voe/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
vo = voe; % new volumetric flow rate

i=(2*Nreac+2):3*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;

ri=y(iTA).^nta.*y(iSC).^nsc;
ri1=y(iCA).*ri;

ri2=ri1.*(y(iM2)+k2*y(iM3));
ri3=ri1.*(y(iM0)+k2*y(iM1));
ri4=ri1.*(y(iM1)+k2*y(iM2));

ajac=ajac+sparse(iCA,iCA-7,vo/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-vo/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*ri1,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*ri1*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vo/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-vo/dv+k3*y(iCA).*ri*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*ri.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*ri1,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*nsc*ri3./y(iSC),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*nta*ri3./y(iTA),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vo/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-vo/dv+2*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*ri.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*nsc*ri4./y(iSC),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*nta*ri4./y(iTA),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*ri1,np,np);

ajac=ajac+sparse(iM3,iM3-7,vo/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-vo/dv+3*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*ri1,np,np);

% 4th PFR
i=3*Nreac+1; % Entrance of third PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_4; 
vow=vo;

ajac=ajac+sparse(iCA,iCA-7,vow/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-voe/dv - dens*kv*3/mwAgNO3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vow/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-voe/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vow/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-voe/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

ajac=ajac+sparse(iM3,iM3-7,vow/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-voe/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
vo = voe; % new volumetric flow rate

i=(3*Nreac+2):4*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;

ri=y(iTA).^nta.*y(iSC).^nsc;
ri1=y(iCA).*ri;

ri2=ri1.*(y(iM2)+k2*y(iM3));
ri3=ri1.*(y(iM0)+k2*y(iM1));
ri4=ri1.*(y(iM1)+k2*y(iM2));

ajac=ajac+sparse(iCA,iCA-7,vo/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-vo/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*ri1,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*ri1*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vo/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-vo/dv+k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*ri.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*ri1,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*nsc*ri3./y(iSC),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*nta*ri3./y(iTA),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vo/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-vo/dv+2*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*ri.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*nsc*ri4./y(iSC),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*nta*ri4./y(iTA),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*ri1,np,np);

ajac=ajac+sparse(iM3,iM3-7,vo/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-vo/dv+3*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*ri1,np,np);

% 5th PFR
i=4*Nreac+1; % Entrance of fourth PFR
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;
voe=vo+vo_AgNO3_5; 
vow=vo;

ajac=ajac+sparse(iCA,iCA-7,vow/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-voe/dv - dens*kv*3/mwAgNO3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vow/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-voe/dv+k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM0)+k2*y(iM1)),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vow/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-voe/dv+2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM1)+k2*y(iM2)),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

ajac=ajac+sparse(iM3,iM3-7,vow/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-voe/dv+3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*y(iTA).^nta.*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*y(iCA).*y(iTA).^nta.*nsc.*y(iSC).^(nsc-1).*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*y(iCA).*nta.*y(iTA).^(nta-1).*y(iSC).^nsc.*(y(iM2)+k2*y(iM3)),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*y(iCA).*y(iTA).^nta.*y(iSC).^nsc,np,np);

vo = voe; % new volumetric flow rate

i=(4*Nreac+2):5*Nreac;
iCA=7*(i-1)+1; 
iSC=iCA+1;
iTA=iSC+1;
iM0=iTA+1; 
iM1=iM0+1; 
iM2=iM1+1; 
iM3=iM2+1;

ri=y(iTA).^nta.*y(iSC).^nsc;
ri1=y(iCA).*ri;

ri2=ri1.*(y(iM2)+k2*y(iM3));
ri3=ri1.*(y(iM0)+k2*y(iM1));
ri4=ri1.*(y(iM1)+k2*y(iM2));

ajac=ajac+sparse(iCA,iCA-7,vo/dv,np,np); 
ajac=ajac+sparse(iCA,iCA,-vo/dv - dens*kv*3/mwAgNO3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iCA,iTA,- dens*kv*3/mwAgNO3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iCA,iSC,- dens*kv*3/mwAgNO3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iCA,iM2,- dens*kv*3/mwAgNO3*k3*ri1,np,np);
ajac=ajac+sparse(iCA,iM3,- dens*kv*3/mwAgNO3*k3*ri1*k2,np,np);


ajac=ajac+sparse(iM1,iM1-7,vo/dv,np,np); 
ajac=ajac+sparse(iM1,iM1,-vo/dv+k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM1,iCA,k3*ri.*(y(iM0)+k2*y(iM1)),np,np); 
ajac=ajac+sparse(iM1,iM0,k3*ri1,np,np); 
ajac=ajac+sparse(iM1,iSC,k3*nsc*ri3./y(iSC),np,np); 
ajac=ajac+sparse(iM1,iTA,k3*nta*ri3./y(iTA),np,np); 


ajac=ajac+sparse(iM2,iM2-7,vo/dv,np,np); 
ajac=ajac+sparse(iM2,iM2,-vo/dv+2*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM2,iCA,2*k3*ri.*(y(iM1)+k2*y(iM2)),np,np); 
ajac=ajac+sparse(iM2,iSC,2*k3*nsc*ri4./y(iSC),np,np);
ajac=ajac+sparse(iM2,iTA,2*k3*nta*ri4./y(iTA),np,np);
ajac=ajac+sparse(iM2,iM1,2*k3*ri1,np,np);

ajac=ajac+sparse(iM3,iM3-7,vo/dv,np,np); 
ajac=ajac+sparse(iM3,iM3,-vo/dv+3*k3*ri1*k2,np,np); 
ajac=ajac+sparse(iM3,iCA,3*k3*ri.*(y(iM2)+k2*y(iM3)),np,np); 
ajac=ajac+sparse(iM3,iSC,3*k3*nsc*ri2./y(iSC),np,np);
ajac=ajac+sparse(iM3,iTA,3*k3*nta*ri2./y(iTA),np,np);
ajac=ajac+sparse(iM3,iM2,3*k3*ri1,np,np);

    end







end