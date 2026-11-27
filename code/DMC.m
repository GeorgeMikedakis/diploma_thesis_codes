classdef DMC < matlab.System

    properties (Access = private)
        % Solver
        solver; print_flag
        % Lower and upper bounds for constraint vector
        lbg; ubg
        % Control and prediction horizon
        ch; ph
        % Previous values for u and du
        past_vars;
        % previous solution
        prev_x0
    end

    methods (Static)

        function dG = DynamicMatrix(step, step_horizon, control_horizon, prediction_horizon)
        
            pG=toeplitz(step(1:step_horizon),step(1)*eye(1,step_horizon));           
            if control_horizon>0 && control_horizon<step_horizon
                pG = pG(:,1:(control_horizon+1));    
            end
            
            if step_horizon < prediction_horizon
                Cd = zeros (control_horizon,control_horizon+1);
                for i = 1:control_horizon
                    for j = 1:control_horizon+1
                        if j>i
                            Cd(i,j) = step(step_horizon+i+1-j);
                        else
                            Cd(i,j) = step(step_horizon);
                        end
                    end
                end
                dG = [pG; Cd];  
            else
                dG = pG(1:prediction_horizon,:);
            end
        end

        function Fr = FreeResponse(step, step_horizon, prediction_horizon, control_horizon)
            warning('off','all')
            x=step(1:step_horizon-1);
            A=hankel(step(2:step_horizon),step(2:step_horizon));
            for i=1:step_horizon-1
                for j=1:step_horizon-1
                    if i+j>step_horizon
                        A(i,j) = step(step_horizon);
                    end
                end
            end
            B = A-repmat(x(:)',step_horizon-1,1);
            if prediction_horizon > step_horizon
                Fr = [B; zeros(control_horizon+1,step_horizon-1)];
                for i=step_horizon:prediction_horizon
                    for j=1:step_horizon-1
                        Fr(i,j) = Fr(i-1,j);
                    end
                end
            else
                Fr = B;
            end   
        end
    end

    methods (Access = protected)
        function num = getNumInputsImpl(~)
            num = 1;
        end
        function num = getNumOutputsImpl(~)
            num = 1;
        end
        function dt1 = getOutputDataTypeImpl(~)
        	dt1 = 'double';
        end
        function dt1 = getInputDataTypeImpl(~)
        	dt1 = 'double';
        end
        function sz1 = getOutputSizeImpl(~)
        	sz1 = [1,6];
        end
        function sz1 = getInputSizeImpl(~)
        	sz1 = [1,1];
        end
        function cp1 = isInputComplexImpl(~)
        	cp1 = false;
        end
        function cp1 = isOutputComplexImpl(~)
        	cp1 = false;
        end
        function fz1 = isInputFixedSizeImpl(~)
        	fz1 = true;
        end
        function fz1 = isOutputFixedSizeImpl(~)
        	fz1 = true;
        end

        %% Function that sets Sample Time
        function sts = getSampleTimeImpl(obj)
            load('sim_data.mat','Ts');
            sts = createSampleTime(obj,'Type','Discrete',...
            'SampleTime',Ts,'OffsetTime',0);
        end

        %% Function that formulates the optimization problem only once
        function setupImpl(obj,~)

            % Query Sample Time
            sampletime = getSampleTime(obj);
            sts = sampletime.SampleTime;
            fprintf('Sample Time = %.1f\n',sts);
            fprintf('<strong>Formulating Optimization Problem...</strong>\n')

            % Import CasADi workspace
            import casadi.*
           
            %% Load Preliminary Data
            % Step response coefficients 
            sr = load('sim_data.mat','sr').sr; 
            % Number of step response coefficients 
            lpin = size(sr,1);  
            % Number of manipulated variables
            nu = size(sr,2);

            %% DMC Time Horizons
            obj.ph = evalin('base', get_param('Closed_Loop/DMC Parameters/P','Value')); % prediction horizon
            obj.ch = evalin('base', get_param('Closed_Loop/DMC Parameters/C','Value')); % control horizon

            %% Control variables
            % Controlled variables
            y1 = SX.sym('y1',obj.ph+1,1);  
            % Number of controlled variables
            ny = 1;

            % Slack variables
            emin1 = SX.sym('emin1',obj.ph+1,1);
            emax1 = SX.sym('emax1',obj.ph+1,1);

            % Manipulated variables
            du1 = SX.sym('du1',obj.ch+1,1); 
            du2 = SX.sym('du2',obj.ch+1,1); 
            du3 = SX.sym('du3',obj.ch+1,1); 
            du4 = SX.sym('du4',obj.ch+1,1); 
            du5 = SX.sym('du5',obj.ch+1,1); 
            du6 = SX.sym('du6',obj.ch+1,1); 

            %% Step Model Matrices
            % Dynamic matrices
            dG11 = DMC.DynamicMatrix(sr(:,1),lpin,obj.ch,obj.ph);
            dG21 = DMC.DynamicMatrix(sr(:,2),lpin,obj.ch,obj.ph);
            dG31 = DMC.DynamicMatrix(sr(:,3),lpin,obj.ch,obj.ph);
            dG41 = DMC.DynamicMatrix(sr(:,4),lpin,obj.ch,obj.ph);
            dG51 = DMC.DynamicMatrix(sr(:,5),lpin,obj.ch,obj.ph);
            dG61 = DMC.DynamicMatrix(sr(:,6),lpin,obj.ch,obj.ph);
            
            % Free response matrices
            Fr11 = DMC.FreeResponse(sr(:,1),lpin,obj.ph,obj.ch);  
            Fr21 = DMC.FreeResponse(sr(:,2),lpin,obj.ph,obj.ch);  
            Fr31 = DMC.FreeResponse(sr(:,3),lpin,obj.ph,obj.ch);  
            Fr41 = DMC.FreeResponse(sr(:,4),lpin,obj.ph,obj.ch);  
            Fr51 = DMC.FreeResponse(sr(:,5),lpin,obj.ph,obj.ch);  
            Fr61 = DMC.FreeResponse(sr(:,6),lpin,obj.ph,obj.ch);  
            
            %% Parameter vector for feedback information     
            % Construct P vector 
            P = SX.sym('P', 4*ny + 2*nu + 3*ny + nu + nu*(lpin-1)); 
            % Measurements, set-point and bounds for the controlled variable: 
            y1(1) = P(1); % initial state for controlled var1
            ysp1  = P(2); % reference vector for controlled var1
            ymin1 = P(3); % lower bound for controlled var1
            ymax1 = P(4); % upper bound for controlled var1

            % Bounds for the manipulated variables
            umin1 = P(5);  umax1 = P(6);  % bounds for manipulated var1
            umin2 = P(7);  umax2 = P(8);  % bounds for manipulated var2
            umin3 = P(9);  umax3 = P(10); % bounds for manipulated var3
            umin4 = P(11); umax4 = P(12); % bounds for manipulated var4
            umin5 = P(13); umax5 = P(14); % bounds for manipulated var5
            umin6 = P(15); umax6 = P(16); % bounds for manipulated var6
            % Toggle values
            togglesp = P(17);             % toggle for setpoint
            toggle1  = P(18);             % toggle for var1 lower bound
            toggle2  = P(19);             % toggle for var1 upper bound

            % Positions before past du feedback values
            nf = 4*ny + 2*nu + 3*ny + nu; 

            %% Predictive Models
            % Initialize vector of constraints
            g = [];
            % Mean Diameter Predictions based on the Step Response Model
            for k = 1:obj.ph
                y1(k+1) = dG11(k,:)*du1 + Fr11(k,:)*P(nf+1:nf+lpin-1) + ...
                          dG21(k,:)*du2 + Fr21(k,:)*P(nf+lpin:nf+2*(lpin-1)) + ...
                          dG31(k,:)*du3 + Fr31(k,:)*P(nf+2*lpin-1:nf+3*(lpin-1)) + ...
                          dG41(k,:)*du4 + Fr41(k,:)*P(nf+3*lpin-2:nf+4*(lpin-1)) + ...
                          dG51(k,:)*du5 + Fr51(k,:)*P(nf+4*lpin-3:nf+5*(lpin-1)) + ...
                          dG61(k,:)*du6 + Fr61(k,:)*P(nf+5*lpin-4:end) + y1(1); 
                g = [g ; y1(k)];
                g = [g ; emin1(k)];
                g = [g ; emax1(k)];
            end
            % Bound last elements of slack variables
            g = [g ; emin1(end)];
            g = [g ; emax1(end)];
            
            %% Tuning Weights 

            % Define Q,R matrices:weighting positive matrices for the output deviations 
            % and the manipulated input increments  

            % Dimensions of Q: (ny x ny) , ny the number of output variables
            q1 = evalin('base', get_param('Closed_Loop/DMC Parameters/q1','Value'));
            Q = q1*togglesp;

            % Dimensions of R: (nu x nu) , nu the number of manipulated variables
            r1 = evalin('base', get_param('Closed_Loop/DMC Parameters/r1','Value'));
            r2 = evalin('base', get_param('Closed_Loop/DMC Parameters/r2','Value'));
            r3 = evalin('base', get_param('Closed_Loop/DMC Parameters/r3','Value'));
            r4 = evalin('base', get_param('Closed_Loop/DMC Parameters/r4','Value'));
            r5 = evalin('base', get_param('Closed_Loop/DMC Parameters/r5','Value'));
            r6 = evalin('base', get_param('Closed_Loop/DMC Parameters/r6','Value'));
            R = diag([r1, r2, r3, r4, r5, r6]); 

            % Penalty weights for soft constraints
            W1 = evalin('base', get_param('Closed_Loop/DMC Parameters/W1','Value'));
            W2 = evalin('base', get_param('Closed_Loop/DMC Parameters/W2','Value'));
            Wmin1 = W1*toggle1; %1e4
            Wmax1 = W2*toggle2; %1e4

            %% Objective Function
            % Initialize J
            J = 0;
           
            for k = 1:obj.ph
                if k<=obj.ch+1
                    J = J + (y1(k+1)-ysp1)^2 * Q + Wmin1*emin1(k+1) + Wmax1*emax1(k+1) + ...
                            [du1(k) du2(k) du3(k) du4(k) du5(k) du6(k)]*R*[du1(k) du2(k) du3(k) du4(k) du5(k) du6(k)]';
                    
                    % Bounds for manipulated variables (hard constraints)
                    g = [g ; sum(du1(1:k)) + P(nf-nu+1) - umin1];  % umin1 <= u1 => u1 - umin1 >= 0
                    g = [g ; umax1 - sum(du1(1:k)) - P(nf-nu+1)];  % u1 <= umax1 => umax1 - u1 >= 0
                    g = [g ; sum(du2(1:k)) + P(nf-nu+2) - umin2];  % umin2 <= u2 => u2 - umin2 >= 0 
                    g = [g ; umax2 - sum(du2(1:k)) - P(nf-nu+2)];  % u2 <= umax2 => umax2 - u2 >= 0
                    g = [g ; sum(du3(1:k)) + P(nf-nu+3) - umin3];  % umin3 <= u3 => u3 - umin3 >= 0
                    g = [g ; umax3 - sum(du3(1:k)) - P(nf-nu+3)];  % u3 <= umax3 => umax3 - u3 >= 0
                    g = [g ; sum(du4(1:k)) + P(nf-nu+4) - umin4];  % umin4 <= u4 => u4 - umin4 >= 0
                    g = [g ; umax4 - sum(du4(1:k)) - P(nf-nu+4)];  % u4 <= umax4 => umax4 - u4 >= 0
                    g = [g ; sum(du5(1:k)) + P(nf-nu+5) - umin5];  % umin5 <= u5 => u5 - umin5 >= 0
                    g = [g ; umax5 - sum(du5(1:k)) - P(nf-nu+5)];  % u5 <= umax5 => umax5 - u5 >= 0
                    g = [g ; sum(du6(1:k)) + P(nf) - umin6];       % umin6 <= u6 => u6 - umin6 >= 0
                    g = [g ; umax6 - sum(du6(1:k)) - P(nf)];       % u6 <= umax6 => umax6 - u6 >= 0
                    
                    % Bounds for controlled variables (soft constraints)
                    g = [g; y1(k+1)  + emin1(k+1) - ymin1];        % y1 >= ymin1 - emin1 => y1 - emin1 - ymin1 >= 0
                    g = [g; emax1(k+1) + ymax1 - y1(k+1)];         % y1 <= ymax1 + emax1 => ymax1 + emax1 - y1 >= 0
                else
                    J=J+(y1(k+1)-ysp1)^2*Q+Wmin1*emin1(k+1)+Wmax1*emax1(k+1);
                    
                    g = [g; y1(k+1) + emin1(k+1) - ymin1];        % y1 >= ymin1 - emin1 => y1 - emin1 - ymin1 >= 0
                    g = [g; emax1(k+1) + ymax1 - y1(k+1)];        % y1 <= ymax1 + emax1 => ymax1 + emax1 - y1 >= 0
                end        
            end

            %% Constraint Bounds 

            % Lower bounds for slack and manipulated variables are defined during initialization of lbg
            obj.lbg = zeros(length(g),1);
            % Unconstrained output predictions
            obj.lbg(1:3:3*obj.ph) = -inf;

            % Upper bounds for slack and manipulated variables are defined during initialization of ubg
            obj.ubg = inf*ones(length(g),1);
           
            % Set first element of all slack variables equal to 0
            obj.ubg(2) = 0; % Upper bound for emin1
            obj.ubg(3) = 0; % Upper bound for emax1

            %% NLP Solver
            % Create an NLP solver
            prob = struct('f', J, 'x', vertcat(du1,du2,du3,du4,du5,du6,emin1,emax1), 'g', g, 'p', P);
            opts = struct;
            opts.ipopt.print_level = 0;
            opts.print_time = 0;
            opts.ipopt.sb = 'yes';
            opts.ipopt.warm_start_init_point = 'yes';
            % Assign solver to class property
            obj.solver = nlpsol('solver','ipopt',prob,opts);

            % Initialize past values for u and du and previous solution
            obj.past_vars = struct('u', zeros(nu,1), 'du1', zeros(lpin-1,1), 'du2', zeros(lpin-1,1), ...
                     'du3', zeros(lpin-1,1), 'du4', zeros(lpin-1,1), 'du5', zeros(lpin-1,1), 'du6', zeros(lpin-1,1));
            obj.prev_x0 = zeros(size(vertcat(du1,du2,du3,du4,du5,du6,emin1,emax1),1), 1);
            obj.print_flag = false; % Initialize the flag

        end

        %% Function that calls the optimizer and solves the OCP
        function du = stepImpl(obj,p)
          
            %% Solve the optimization problem  
            if ~obj.print_flag 
                fprintf('<strong>Solving Optimization Problem...</strong>\n')
                obj.print_flag  = true; % Set the flag to true after printing
            end
            
            % Construct parameter vector based on feedback information
            parameters = [p; obj.past_vars.u; obj.past_vars.du1; obj.past_vars.du2; obj.past_vars.du3; obj.past_vars.du4; obj.past_vars.du5; obj.past_vars.du6];
            % Extract optimal solution
            sol = obj.solver('lbg', obj.lbg, 'ubg', obj.ubg,'p',parameters, 'x0', obj.prev_x0);
            % Store solution to use as initial guess in next time instance
            obj.prev_x0 = full(sol.x);

            % Select first control action
            du = [full(sol.x(1)) full(sol.x(obj.ch+1+1)) ...
                 full(sol.x(2*(obj.ch+1)+1)) full(sol.x(3*(obj.ch+1)+1)) ...
                 full(sol.x(4*(obj.ch+1)+1)) full(sol.x(5*(obj.ch+1)+1))];

            % Update past input deviation and control signals
            obj.past_vars.u = du' + obj.past_vars.u;
            obj.past_vars.du1 = [du(1); obj.past_vars.du1(1:end-1)];
            obj.past_vars.du2 = [du(2); obj.past_vars.du2(1:end-1)];
            obj.past_vars.du3 = [du(3); obj.past_vars.du3(1:end-1)];
            obj.past_vars.du4 = [du(4); obj.past_vars.du4(1:end-1)];
            obj.past_vars.du5 = [du(5); obj.past_vars.du5(1:end-1)];
            obj.past_vars.du6 = [du(6); obj.past_vars.du6(1:end-1)];
            
        end
    end
end