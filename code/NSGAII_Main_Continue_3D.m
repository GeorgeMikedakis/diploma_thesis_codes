% =========================================================================
% SCRIPT: NSGAII_Main_Continue_3D.m
% AUTHOR: Georgios S. Mikedakis
% UNIVERSITY: National Technical University of Athens (NTUA)
% SCHOOL: School of Chemical Engineering
% SUPERVISOR: Prof. Haralambos Sarimveis
% DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
%                 (SSbD) Framework to MPC Tuning in Nanoparticle 
%                 Manufacturing using Bayesian Multi-objective Optimization
%
% DESCRIPTION: Executes direct 3D Multi-Objective Genetic Algorithm (NSGA-II / 
% gamultiobj) on the high-fidelity Simulink MPC model. Maps dynamic trade-offs 
% between CO2 emissions, E-factor, and Lost Product in a 7D logarithmic 
% decision domain. Seeding initialized by resuming from last 50 evaluated 
% points in Excel. Features real-time 3D Pareto and Hypervolume coverage 
% monitors identical to TSEMO.
% =========================================================================
clear; clc; close all;


%% --- 0. Start Logging & Parallel Pool ---

% Initialize logging to capture terminal outputs for debugging and records
current_time=datetime('now', 'Format', 'ddMM_HHmm');
log_filename=['NSGAII_3D_Log_', char(current_time), '.txt'];
diary(log_filename);
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Logging started in: ', log_filename, '</strong>']);

% Configure and initialize the parallel pool for concurrent Simulink evaluations
num_workers=3;
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Initializing Parallel Pool for NSGA-II Workers...</strong>']);
poolobj=gcp('nocreate');
if isempty(poolobj)
    poolobj=parpool(num_workers);
elseif poolobj.NumWorkers~=num_workers
    delete(poolobj);
    poolobj=parpool(num_workers);
end

% --- Prevent MATLAB from auto-shutting down the pool during long runs ---
poolobj.IdleTimeout=Inf;

% Crucial: Attach dependency files to the workers to prevent scope errors
addAttachedFiles(poolobj, {'DMC.m', 'MoM_Model.m', 'sim_data.mat', 'Closed_Loop.slx', 'objective_evaluation.m'});

% Load required workspace variables for Simulink model into Base Workspace
load('sim_data.mat');
pctRunOnAll('load(''sim_data.mat'');');


%% --- 1. Problem Definition & Initial Population Seeding from Excel Resume ---

% Define problem dimensions
no_outputs=3;
no_inputs=7;

% Define exact logarithmic search boundaries provided by DoE analysis
lb=[log10(0.10), log10(0.004), log10(0.004), log10(0.005), log10(0.004), log10(0.005), log10(0.005)];
ub=[log10(220), log10(300), log10(370), log10(300), log10(250), log10(385), log10(210)];

disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Loading streaming evaluation log for optimization resume...</strong>']);
df=readtable('dataset_raw.xlsx', 'PreserveVariableNames', true);
X_all_hist=df{:, {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'}};
Y_all_hist=df{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]', 'Lost Product [μg]'}};

% Filter out NaNs to keep only statistically stable candidate points
valid_idx=~isnan(Y_all_hist(:, 1)) & ~isnan(Y_all_hist(:, 2)) & ~isnan(Y_all_hist(:, 3));
X_valid=X_all_hist(valid_idx, :);
Y_valid=Y_all_hist(valid_idx, :);
df_valid=df(valid_idx, :);

% Map variables to normalized logarithmic domain for distance calculations
X_pool=log10(X_valid);

% --- Resume Setup: Copy v1 to v2 and Load last 50 evaluated points ---
excel_source='NSGAII_Streaming_Evaluations_3D_v1.xlsx';
excel_raw_evals='NSGAII_Streaming_Evaluations_3D_v2.xlsx';

if ~isfile(excel_raw_evals)
    copyfile(excel_source, excel_raw_evals);
end

df_stream=readtable(excel_raw_evals, 'PreserveVariableNames', true);
X_last_50_real=df_stream{end-49:end, {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'}};
Y_last_50_real=df_stream{end-49:end, {'CO2 [g]', 'E-factor [kg_waste/mg_product]', 'Lost Product [μg]'}};

X_init=log10(X_last_50_real);
Y_init=Y_last_50_real;
fprintf('[%s] Resuming optimization: Loaded last 50 evaluated points from Excel.\n', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')));


%% --- 2. Initialize Excel File for Streaming Raw Evaluations ---


%% --- 3. Define Objective Function Wrapper & Telemetry ---

% Create a parallel DataQueue to safely handle telemetry on the master node
dq=parallel.pool.DataQueue;
afterEach(dq, @(data)nsga2_monitoring_callback(data));

% Prime persistent timer and bounds right before launch
nsga2_live_monitor([], [], 'init');

% Dynamically point gamultiobj to local thread-safe 3D evaluation wrapper with lookup
f=@(x)evaluate_3d_wrapper(x, dq, X_init, Y_init);


%% --- 4. NSGA-II Solver Options Setup ---

disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Configuring gamultiobj Algorithm Options...</strong>']);

% Configure options for fair sample efficiency benchmark (50 initial resume points)
pop_size=50;
max_generations=50;

options=optimoptions('gamultiobj', ...
    'PopulationSize', pop_size, ...
    'InitialPopulationMatrix', X_init, ...
    'MaxGenerations', max_generations, ...
    'FunctionTolerance', 0, ...            % Disable early termination based on Pareto spread
    'MaxStallGenerations', Inf, ...         % Ensure algorithm runs all generations
    'UseParallel', true, ...
    'OutputFcn', @nsga2_live_monitor, ...
    'Display', 'iter');

% --- Pre-compile Simulink model via warm-up simulation on Master thread ---
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Pre-compiling Simulink model via warm-up simulation...</strong>']);
dq_dummy=parallel.pool.DataQueue;
afterEach(dq_dummy, @(x)[]);
objective_evaluation(X_init(1, :), dq_dummy);
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Simulink model successfully pre-compiled!</strong>']);


%% --- 5. Launch Optimization Sweep ---

disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Launching Direct Simulation NSGA-II Optimization...</strong>']);
t_global_optimization=tic;

% Execute the native NSGA-II algorithm
[Xpareto_log, Ypareto]=gamultiobj(f, no_inputs, [], [], [], [], lb, ub, [], options);
exec_time=toc(t_global_optimization);
fprintf('[%s] <strong>NSGA-II 3D Optimization completed in %.2f hours!</strong>\n', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), exec_time/3600);


%% --- 6. Post-Processing & Export ---

% Denormalize inputs back to physical domain
Xpareto_real=10.^Xpareto_log;

% Construct and export final Pareto optimal set to Excel
optimal_solutions=array2table([Xpareto_real, Ypareto], 'VariableNames', {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'CO2_g', 'E_factor', 'Lost_Product_ug'});
optimal_solutions=sortrows(optimal_solutions, 'E_factor');
writetable(optimal_solutions, 'NSGAII_Direct_Pareto_3D_v2.xlsx');
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Pareto Solutions saved to NSGAII_Direct_Pareto_3D_v2.xlsx</strong>']);


%% --- 7. Visualization & Excel Formatting ---

% Sort Pareto points by first objective
[~, sort_idx]=sort(Ypareto(:, 1));
Ypareto_sorted=Ypareto(sort_idx, :);

% Generate publish-ready 3D Pareto Front figure
fig=figure('Name', 'NSGA-II Direct Pareto 3D', 'Color', 'w', 'Position', [100, 100, 650, 500]);
scatter3(Ypareto(:, 1), Ypareto(:, 2), Ypareto(:, 3), 40, [0.8, 0.2, 0.2], 'filled');
hold on;
scatter3(Y_init(:, 1), Y_init(:, 2), Y_init(:, 3), 15, [0.7, 0.7, 0.7], 'filled', 'MarkerFaceAlpha', 0.5);
view(3);
zlabel('Lost Product [\mug]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);

% Format axes for publication standards
ax=gca;
box on;
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'FontSize', 11, 'LineWidth', 1.0, 'GridColor', 'k', 'GridAlpha', 0.1, 'TickDir', 'out', 'ZScale', 'log');
grid on;

% Apply labels, titles and legend
xlabel('CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);
ylabel('E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);
title('NSGA-II 3D Pareto Front (Direct Simulation)', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 13);
lgd=legend('NSGA-II Pareto Front', 'Resume Base Samples', 'Location', 'best');
set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k', 'FontSize', 10);

% Stop logging
diary off;

% Apply professional COM formatting to generated Excel sheets
files_to_format={excel_raw_evals, 'NSGAII_Direct_Pareto_3D_v2.xlsx'};
for f_idx=1:length(files_to_format)
    try
        Excel=actxserver('Excel.Application');
        Workbook=Excel.Workbooks.Open(fullfile(pwd, files_to_format{f_idx}));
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

        % Clear COM handles to terminate background EXCEL.EXE processes
        delete(Workbook);
        delete(Excel);
    catch
        % Fallback if Excel COM server is busy or locked
    end
end


%% --- LOCAL FUNCTIONS ---

function fitness_3d=evaluate_3d_wrapper(x_log, dq, X_init, Y_init)
    tol=1e-8;

    % Check static initial population pool first
    match_idx=find(all(abs(X_init-x_log)<tol, 2), 1);
    if ~isempty(match_idx)
        fitness_3d=Y_init(match_idx, :);
        return;
    end

    % Check dynamic streaming evaluations logged on disk
    excel_file='NSGAII_Streaming_Evaluations_3D_v2.xlsx';
    if isfile(excel_file)
        try
            df_curr=readtable(excel_file, 'PreserveVariableNames', true);
            X_curr_real=df_curr{:, {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'}};
            Y_curr_real=df_curr{:, [11, 15, 9]};
            X_curr_log=log10(X_curr_real);
            match_dyn=find(all(abs(X_curr_log-x_log)<tol, 2), 1);
            if ~isempty(match_dyn)
                fitness_3d=Y_curr_real(match_dyn, :);
                return;
            end
        catch
            % Proceed to simulation if file is locked during parallel append
        end
    end

    % Execute high-fidelity Simulink evaluation only for unique points
    [fitness_3d, ~]=objective_evaluation(x_log, dq);
end


function nsga2_monitoring_callback(current_results)

    % Append data safely to Excel file from Master thread DataQueue
    writematrix(current_results, 'NSGAII_Streaming_Evaluations_3D_v2.xlsx', 'Sheet', 1, 'WriteMode', 'append');
end


function [state, options, changed]=nsga2_live_monitor(options, state, flag)
    changed=false;
    persistent CO2_utopia CO2_nadir EF_utopia EF_nadir LP_utopia LP_nadir hv_history_vector start_time;

    % Initialize bounds and timer before algorithm execution
    if strcmp(flag, 'init')
        hv_history_vector=[];
        start_time=tic;

        % Load raw dataset to establish global Utopia/Nadir bounds
        df_raw=readtable('dataset_raw.xlsx', 'PreserveVariableNames', true);
        Y_raw_hist=df_raw{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]'}};
        valid_raw_idx=~isnan(Y_raw_hist(:, 1)) & ~isnan(Y_raw_hist(:, 2));
        Y_raw_valid=Y_raw_hist(valid_raw_idx, :);
        LP_raw_hist=df_raw{:, 9};
        LP_raw_valid=LP_raw_hist(valid_raw_idx);

        CO2_utopia=min(Y_raw_valid(:, 1), [], 'omitnan');
        CO2_nadir=max(Y_raw_valid(:, 1), [], 'omitnan');
        EF_utopia=min(Y_raw_valid(:, 2), [], 'omitnan');
        EF_nadir=max(Y_raw_valid(:, 2), [], 'omitnan');
        LP_utopia=min(LP_raw_valid, [], 'omitnan');
        LP_nadir=max(LP_raw_valid, [], 'omitnan');
        return;
    end

    % Trigger live monitoring at the end of each generation
    if strcmp(flag, 'iter') || strcmp(flag, 'done')
        current_gen=state.Generation;
        max_gens=options.MaxGenerations;

        % Read all accumulated evaluations recorded on disk
        excel_file='NSGAII_Streaming_Evaluations_3D_v2.xlsx';
        if isfile(excel_file)

            % Try reading file with retry logic to prevent Windows Excel file-lock crashes
            df_stream=[];
            for retry=1:5
                try
                    df_stream=readtable(excel_file, 'PreserveVariableNames', true);
                    break;
                catch
                    pause(0.5);
                end
            end

            if isempty(df_stream)
                return;
            end

            Y_stream=df_stream{:, [11, 15, 9]};
            valid_stream_idx=~isnan(Y_stream(:, 1)) & ~isnan(Y_stream(:, 2)) & ~isnan(Y_stream(:, 3)) & Y_stream(:, 1)<1e5;
            Y_stream_valid=Y_stream(valid_stream_idx, :);

            % Compute true Pareto front across all evaluated points so far
            stream_front_idx=paretofront(Y_stream_valid);
            Y_stream_pareto=Y_stream_valid(stream_front_idx, :);

            % Calculate Normalized Hypervolume Coverage (%) using Nadir [1.05, 1.05, 1.05]
            Y_pareto_scaled=zeros(size(Y_stream_pareto));
            Y_pareto_scaled(:, 1)=(Y_stream_pareto(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
            Y_pareto_scaled(:, 2)=(Y_stream_pareto(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
            Y_pareto_scaled(:, 3)=(Y_stream_pareto(:, 3)-LP_utopia)/(LP_nadir-LP_utopia);
            hv_ref=[1.05, 1.05, 1.05];
            abs_hv_live=hypervolume_3D_local(Y_pareto_scaled, hv_ref);
            current_hv_coverage=(abs_hv_live/prod(hv_ref))*100;
            hv_history_vector(current_gen)=current_hv_coverage;

            % Telemetry Calculation
            elapsed_sec=toc(start_time);
            avg_time_per_gen=elapsed_sec/current_gen;
            remaining_gens=max_gens-current_gen;
            eta_seconds=remaining_gens*avg_time_per_gen;
            eta_hours=floor(eta_seconds/3600);
            eta_minutes=floor(mod(eta_seconds, 3600)/60);

            [matlabMem, ~]=memory;
            ram_used_gb=matlabMem.MemUsedMATLAB/1e9;

            % Print timestamped block to Command Window
            time_stamp=char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss'));
            fprintf('\n========================================================================\n');
            fprintf('[%s] <strong>NSGA-II GENERATION %d / %d COMPLETE</strong>\n', time_stamp, current_gen, max_gens);
            fprintf('[%s] Estimated Time Left (ETA): %dh %dm\n', time_stamp, eta_hours, eta_minutes);
            fprintf('[%s] Master MATLAB RAM Usage: %.2f GB\n', time_stamp, ram_used_gb);
            fprintf('[%s] Current Hypervolume Coverage: %.2f%%\n', time_stamp, current_hv_coverage);
            fprintf('========================================================================\n\n');

            % Live Visualizations
            fig_width=15;
            fig_height=11;
            font_size=10;
            j_color=[0.15, 0.15, 0.15];

            % Figure 1: Live Pareto Front
            fig1=findobj('type', 'figure', 'name', 'NSGA-II Live Optimization Monitor');
            if isempty(fig1)
                fig1=figure('Name', 'NSGA-II Live Optimization Monitor', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 5, fig_width, fig_height]);
            else
                figure(fig1);
            end
            clf;
            ax1=axes('Parent', fig1);
            set(ax1, 'Position', [0.14, 0.15, 0.78, 0.75]);
            hold(ax1, 'on');
            set(ax1, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'BoxStyle', 'full', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'ZColor', j_color, 'ZScale', 'log');
            scatter3(ax1, Y_stream_pareto(:, 1), Y_stream_pareto(:, 2), Y_stream_pareto(:, 3), 30, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'Current Pareto Front');
            scatter3(ax1, Y_stream_valid(:, 1), Y_stream_valid(:, 2), Y_stream_valid(:, 3), 15, [0.7, 0.7, 0.7], 'filled', 'MarkerFaceAlpha', 0.4, 'DisplayName', 'All Evaluated Points');
            view(ax1, 3);
            xlabel(ax1, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
            ylabel(ax1, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
            zlabel(ax1, 'Lost Product [\mug]', 'FontWeight', 'bold', 'Color', j_color);
            title(ax1, sprintf('Real-Time NSGA-II Pareto Front (Generation %d/%d)', current_gen, max_gens), 'FontWeight', 'bold', 'Color', j_color);
            grid(ax1, 'on');
            set(ax1, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
            lgd1=legend(ax1, 'Location', 'best');
            set(lgd1, 'FontSize', font_size-1, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');
            drawnow;

            % Figure 2: Live Hypervolume Coverage Profile
            fig2=findobj('type', 'figure', 'name', 'NSGA-II Live Hypervolume Monitor');
            if isempty(fig2)
                fig2=figure('Name', 'NSGA-II Live Hypervolume Monitor', 'Color', 'w', 'Units', 'centimeters', 'Position', [16.5, 5, fig_width, fig_height]);
            else
                figure(fig2);
            end
            clf;
            ax2=axes('Parent', fig2);
            set(ax2, 'Position', [0.14, 0.15, 0.78, 0.75]);
            hold(ax2, 'on');
            set(ax2, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color);
            plot(ax2, 1:current_gen, hv_history_vector(1:current_gen), '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'MarkerEdgeColor', [0.8, 0.2, 0.2]);
            ylim(ax2, 'auto');
            xlabel(ax2, 'Algorithm Generation', 'FontWeight', 'bold', 'Color', j_color);
            ylabel(ax2, 'Hypervolume Coverage (%)', 'FontWeight', 'bold', 'Color', j_color);
            title(ax2, sprintf('Hypervolume Convergence Profile (Generation %d/%d)', current_gen, max_gens), 'FontWeight', 'bold', 'Color', j_color);
            grid(ax2, 'on');
            set(ax2, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
            drawnow;
        end
    end
end


function hv=hypervolume_3D_local(Yfront, r)
    AYfront=remove_points_above_ref_local(Yfront, r);
    if isempty(AYfront)
        hv=0;
    else
        normvec=min(AYfront, [], 1);
        A=AYfront-repmat(normvec, size(AYfront, 1), 1);
        A=A*diag(1./(r-normvec));
        A=-A+ones(size(A));
        A=sortrows(A, 3);
        hyp_percentage=hypervolume3D(A, [0, 0, 0], [1, 1, 1]);
        hv=prod(r-normvec)*hyp_percentage;
    end
end


function A=remove_points_above_ref_local(Afront, r)
    [A, ~]=sortrows(Afront);
    for p=1:size(Afront, 2)
        A=A(A(:, p)<=r(p), :);
    end
end