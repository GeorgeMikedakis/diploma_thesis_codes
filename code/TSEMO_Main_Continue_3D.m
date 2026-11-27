% =========================================================================
% SCRIPT: TSEMO_Main_Continue_3D.m
% AUTHOR: Georgios S. Mikedakis
% UNIVERSITY: National Technical University of Athens (NTUA)
% SCHOOL: School of Chemical Engineering
% SUPERVISOR: Prof. Haralambos Sarimveis
% DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
%                 (SSbD) Framework to MPC Tuning in Nanoparticle 
%                 Manufacturing using Bayesian Multi-objective Optimization
%
% DESCRIPTION: Executes direct Bayesian Multi-objective Optimization (TSEMO) 
% on the high-fidelity Simulink MPC model. Bypasses static surrogates to 
% dynamically map the true system response. Initialized via a 7D 
% Kennard-Stone space-filling selection from the historical dataset. 
% Automatically streams and appends every evaluation on-the-fly to a raw 
% metrics Excel sheet to eliminate data loss, while exporting the final 
% Pareto optimal set to a separate spreadsheet.
% =========================================================================
clear; clc; close all;


%% --- 0. Start Logging & Parallel Pool ---

% Initialize logging to capture terminal outputs for debugging and records
current_time=datetime('now', 'Format', 'ddMM_HHmm');
log_filename=['TSEMO_Direct_Log_', char(current_time), '.txt'];
diary(log_filename);
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Logging started in: ', log_filename, '</strong>']);

% Configure and initialize the parallel pool for concurrent Simulink evaluations
num_workers=3;
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Initializing Parallel Pool for TSEMO Workers...</strong>']);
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


%% --- 1. Problem Definition & Resume Data Loading ---

% Define the number of inputs and outputs for the optimization problem
no_outputs=3;
no_inputs=7;

% Define exact logarithmic search boundaries provided by the DoE analysis
lb=[log10(0.10), log10(0.004), log10(0.004), log10(0.005), log10(0.004), log10(0.005), log10(0.005)];
ub=[log10(220), log10(300), log10(370), log10(300), log10(250), log10(385), log10(210)];
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Loading streaming evaluations to resume optimization...</strong>']);
excel_raw_evals='TSEMO_Streaming_Evaluations_3D_v8.xlsx';

df_resume=readtable(excel_raw_evals, 'PreserveVariableNames', true);
X_resume_raw=df_resume{:, {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'}};
Y_resume=df_resume{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]', 'Lost Product [μg]'}};

% Map inputs to the normalized logarithmic domain for TSEMO internal alignment
X_init=log10(X_resume_raw);

% Replace NaNs in objectives with 1e6 penalty to match TSEMO historical memory state
Y_resume(isnan(Y_resume(:, 1)), 1)=1e6;
Y_resume(isnan(Y_resume(:, 2)), 2)=1e6;
Y_resume(isnan(Y_resume(:, 3)), 3)=1e6;
Y_init=Y_resume;
fprintf('[%s] Successfully loaded %d historical points. Resuming from Iteration %d.\n', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), size(X_init, 1), floor((size(X_init, 1)-50)/3));


%% --- 2. Initialize Excel File for Streaming Raw Evaluations ---

excel_raw_evals='TSEMO_Streaming_Evaluations_3D_v9.xlsx';
if isfile('TSEMO_Streaming_Evaluations_3D_v8.xlsx') && ~isfile(excel_raw_evals)
    copyfile('TSEMO_Streaming_Evaluations_3D_v8.xlsx', excel_raw_evals);
end


%% --- 3. Define Objective Function Wrapper ---

% Create a parallel DataQueue to safely handle telemetry on the master node
dq=parallel.pool.DataQueue;
afterEach(dq, @(data)tsemo_monitoring_callback(data));

% Prime the persistent timer right before launch
tsemo_monitoring_callback('init');

% Dynamically point the optimizer to the standalone modular evaluation function
f=@(x)objective_evaluation(x, dq);


%% --- 4. TSEMO Options Setup ---

disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Configuring TSEMO Algorithm Hyperparameters...</strong>']);
opt=TSEMO_options;

% Budget Constraints (Optimized for 9 clean iterations with 3 workers)
opt.maxeval=27;
opt.NoOfBachSequential=3;

% Internal NSGA-II parameters for Gaussian Process surface search
opt.pop=200;
opt.Generation=200;

% Gaussian Process Kernel Settings (Matern 3/2 is standard for physical processes/stiffness)
opt.GP(1).matern=3;
opt.GP(2).matern=3;
opt.GP(3).matern=3;


%% --- 5. Launch Optimization ---

disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Launching Direct Simulation Bayesian Optimization...</strong>']);
t_global_optimization=tic;

% Execute the TSEMO algorithm
[Xpareto_log, Ypareto, X_all, Y_all, XparetoGP, YparetoGP, YparetoGPstd, hypf]=TSEMO_V4(f, X_init, Y_init, lb, ub, opt);
exec_time=toc(t_global_optimization);
fprintf('[%s] <strong>TSEMO Optimization completed in %.2f hours!</strong>\n', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), exec_time/3600);


%% --- 6. Post-Processing & Export ---

% Denormalize inputs back to the physical domain
Xpareto_real=10.^Xpareto_log;

% Construct and export the actual Pareto optimal set to an Excel file
optimal_solutions=array2table([Xpareto_real, Ypareto], 'VariableNames', {'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6', 'CO2_g', 'E_factor', 'Lost_Product_ug'});
optimal_solutions=sortrows(optimal_solutions, 'E_factor');
writetable(optimal_solutions, 'TSEMO_Direct_Pareto.xlsx');
disp(['[', char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss')), '] <strong>Pareto Solutions saved to TSEMO_Direct_Pareto.xlsx</strong>']);


%% --- 7. Visualization & Excel Formatting ---

% Sort the Pareto points by the first objective to fix line plotting issues (Spaghetti bug)
[~, sort_idx]=sort(Ypareto(:, 1));
Ypareto_sorted=Ypareto(sort_idx, :);

% Generate the publish-ready 3D Pareto Front figure
fig=figure('Name', 'TSEMO Direct Pareto', 'Color', 'w', 'Position', [100, 100, 650, 500]);
scatter3(Ypareto(:, 1), Ypareto(:, 2), Ypareto(:, 3), 40, [0.1, 0.4, 0.8], 'filled');
hold on;

% Plot the Kennard-Stone initial points as a background reference
scatter3(Y_init(:, 1), Y_init(:, 2), Y_init(:, 3), 15, [0.7, 0.7, 0.7], 'filled', 'MarkerFaceAlpha', 0.5);
view(3); % Fixes the 3D perspective
zlabel('Lost Product [\mug]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);

% Format axes for scientific publication standards
ax=gca;
box on;
set(ax, 'Color', 'w', 'XColor', 'k', 'YColor', 'k', 'FontSize', 11, 'LineWidth', 1.0, 'GridColor', 'k', 'GridAlpha', 0.1, 'TickDir', 'out', 'ZScale', 'log');
grid on;

% Apply labels, titles and legend
xlabel('CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);
ylabel('E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 12);
title('TSEMO Pareto Front (Direct Simulation)', 'FontWeight', 'bold', 'Color', 'k', 'FontSize', 13);
lgd=legend('TSEMO Pareto Front', 'Initial KS Samples', 'Location', 'best');
set(lgd, 'TextColor', 'k', 'Color', 'w', 'EdgeColor', 'k', 'FontSize', 10);

% Stop logging
diary off;

% Apply professional COM formatting to both generated Excel sheets
files_to_format={excel_raw_evals, 'TSEMO_Direct_Pareto.xlsx'};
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
    catch
        % Fallback if Excel COM server is busy or locked
    end
end


%%
function tsemo_monitoring_callback(current_results)
    persistent eval_counter total_tic CO2_utopia CO2_nadir EF_utopia EF_nadir LP_utopia LP_nadir hv_history_vector initial_completed_iters;
    
    % Check for explicit initialization signal from the master script
    if ischar(current_results) && strcmp(current_results, 'init')
        eval_counter=0;
        hv_history_vector=[];
        initial_completed_iters=0;
        
        % Load raw dataset once to establish baseline Utopia/Nadir bounds
        df_raw=readtable('dataset_raw.xlsx', 'PreserveVariableNames', true);
        Y_raw_hist=df_raw{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]'}};
        valid_raw_idx=~isnan(Y_raw_hist(:, 1)) & ~isnan(Y_raw_hist(:, 2));
        Y_raw_valid=Y_raw_hist(valid_raw_idx, :);
        LP_raw_hist=df_raw{:, 9};
        LP_raw_valid=LP_raw_hist(valid_raw_idx);
        
        % Initialize global data arrays with the historical raw setup
        all_CO2=Y_raw_valid(:, 1);
        all_EF=Y_raw_valid(:, 2);
        all_LP=LP_raw_valid;
        
        % Dynamically append everything TSEMO has found up to this millisecond
        excel_file='TSEMO_Streaming_Evaluations_3D_v9.xlsx';
        if isfile(excel_file)
            df_stream_init=readtable(excel_file, 'PreserveVariableNames', true);
            if size(df_stream_init, 1)>50
                Y_stream_all_init=df_stream_init{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]', 'Lost Product [μg]'}};
                valid_stream_idx=~isnan(Y_stream_all_init(:, 1)) & ~isnan(Y_stream_all_init(:, 2)) & ~isnan(Y_stream_all_init(:, 3)) & Y_stream_all_init(:, 1)<1e5;
                Y_stream_valid_init=Y_stream_all_init(valid_stream_idx, :);
                all_CO2=[all_CO2; Y_stream_valid_init(:, 1)];
                all_EF=[all_EF; Y_stream_valid_init(:, 2)];
                all_LP=[all_LP; Y_stream_valid_init(:, 3)];
            end
        end
        
        % Extract global absolute minimum and maximum values across both files omitting NaNs
        CO2_global_min=min(all_CO2, [], 'omitnan');
        CO2_global_max=max(all_CO2, [], 'omitnan');
        EF_global_min=min(all_EF, [], 'omitnan');
        EF_global_max=max(all_EF, [], 'omitnan');
        LP_global_max=max(all_LP, [], 'omitnan');
        LP_global_min=min(all_LP, [], 'omitnan');
        
        % Map coordinates using the absolute global minimum and maximum values
        CO2_utopia=CO2_global_min;
        CO2_nadir=CO2_global_max;
        EF_utopia=EF_global_min;
        EF_nadir=EF_global_max;
        LP_utopia=LP_global_min;
        LP_nadir=LP_global_max;
        
        % Reconstruct historical hypervolume profile protecting against partial batches
        excel_file='TSEMO_Streaming_Evaluations_3D_v9.xlsx';
        if isfile(excel_file)
            df_stream=readtable(excel_file, 'PreserveVariableNames', true);
            total_rows=size(df_stream, 1);
            if total_rows>50
                actual_bo_evals=total_rows-50;
                initial_completed_iters=floor(actual_bo_evals/3);
                eval_counter=initial_completed_iters*3;
                hv_history_vector=zeros(1, initial_completed_iters);
                Y_stream_all=df_stream{:, {'CO2 [g]', 'E-factor [kg_waste/mg_product]', 'Lost Product [μg]'}};
                
                for c=1:initial_completed_iters
                    current_idx=50+c*3;
                    Y_snapshot=Y_stream_all(1:current_idx, :);
                    valid_snap_idx=~isnan(Y_snapshot(:, 1)) & ~isnan(Y_snapshot(:, 2)) & ~isnan(Y_snapshot(:, 3)) & Y_snapshot(:, 1)<1e5;
                    Y_stream_valid=Y_snapshot(valid_snap_idx, :);
                    
                    snap_front_idx=paretofront(Y_stream_valid);
                    Y_snap_pareto=Y_stream_valid(snap_front_idx, :);
                    
                    Y_snap_scaled=zeros(size(Y_snap_pareto));
                    Y_snap_scaled(:, 1)=(Y_snap_pareto(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
                    Y_snap_scaled(:, 2)=(Y_snap_pareto(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
                    Y_snap_scaled(:, 3)=(Y_snap_pareto(:, 3)-LP_utopia)/(LP_nadir-LP_utopia);
                    
                    % Define the reference point for the scaled space
                    hv_ref=[1.05, 1.05, 1.05];
                    abs_hv=hypervolume_3D(Y_snap_scaled, hv_ref);
                    hv_history_vector(c)=(abs_hv/prod(hv_ref))*100;
                end
            end
        end
        total_tic=tic;
        return;
    end
    
    % Append data safely to the Excel file from the Master thread
    writematrix(current_results, 'TSEMO_Streaming_Evaluations_3D_v9.xlsx', 'Sheet', 1, 'WriteMode', 'append');
    eval_counter=eval_counter+1;
    batch_size=3;
    new_evals_budget=27;
    total_iterations_expected=initial_completed_iters+(new_evals_budget/batch_size);
    
    % Trigger monitoring updates every time a full batch (iteration) completes
    if mod(eval_counter, batch_size)==0
        current_iteration=eval_counter/batch_size;
        
        % Read all streaming evaluations recorded on disk safely
        df_stream=readtable('TSEMO_Streaming_Evaluations_3D_v9.xlsx', 'PreserveVariableNames', true);
        Y_stream=df_stream{:, [11, 15, 9]};
        
        % Filter out potential unstable penalty rows to compute true Pareto front
        valid_stream_idx=~isnan(Y_stream(:, 1)) & ~isnan(Y_stream(:, 2)) & ~isnan(Y_stream(:, 3)) & Y_stream(:, 1)<1e5;
        Y_stream_valid=Y_stream(valid_stream_idx, :);
        
        % Compute the current dynamic Pareto Front
        stream_front_idx=paretofront(Y_stream_valid);
        Y_stream_pareto=Y_stream_valid(stream_front_idx, :);
        
        % 1. Calculate Real-Time Execution ETA based on new iterations only
        elapsed_time_sec=toc(total_tic);
        avg_time_per_iter=elapsed_time_sec/(current_iteration-initial_completed_iters);
        remaining_iters=total_iterations_expected-current_iteration;
        eta_seconds=remaining_iters*avg_time_per_iter;
        eta_hours=floor(eta_seconds/3600);
        eta_minutes=floor(mod(eta_seconds, 3600)/60);
        
        % 2. Monitor Master Session RAM Overhead
        [matlabMem, ~]=memory;
        ram_used_gb=matlabMem.MemUsedMATLAB/1e9;
        
        % 3. Calculate Normalized Hypervolume Coverage (%) using Nadir [1.05, 1.05, 1.05]
        Y_pareto_scaled=zeros(size(Y_stream_pareto));
        Y_pareto_scaled(:, 1)=(Y_stream_pareto(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
        Y_pareto_scaled(:, 2)=(Y_stream_pareto(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
        Y_pareto_scaled(:, 3)=(Y_stream_pareto(:, 3)-LP_utopia)/(LP_nadir-LP_utopia);
        
        % Define the reference point for the scaled space
        hv_ref=[1.05, 1.05, 1.05];
        abs_hv_live=hypervolume_3D(Y_pareto_scaled, hv_ref);
        current_hv_coverage=(abs_hv_live/prod(hv_ref))*100;
        hv_history_vector(current_iteration)=current_hv_coverage;
        
        % Print comprehensive timestamped telemetry block to Command Window
        time_stamp=char(datetime('now', 'Format', 'dd-MMM-yyyy HH:mm:ss'));
        fprintf('\n========================================================================\n');
        fprintf('[%s] <strong>TSEMO MASTER ITERATION %d / %d COMPLETE</strong>\n', time_stamp, current_iteration, total_iterations_expected);
        fprintf('[%s] Estimated Time Left (ETA): %dh %dm\n', time_stamp, eta_hours, eta_minutes);
        fprintf('[%s] Master MATLAB RAM Usage: %.2f GB\n', time_stamp, ram_used_gb);
        fprintf('[%s] Current Hypervolume Coverage: %.2f%%\n', time_stamp, current_hv_coverage);
        fprintf('========================================================================\n\n');
        
        % 4. Live Visualizations (Pareto Front & Hypervolume Convergence)
        [~, sort_idx]=sort(Y_stream_pareto(:, 1));
        Y_sorted_pareto=Y_stream_pareto(sort_idx, :);
        fig_width=15;
        fig_height=11;
        font_size=10;
        j_color=[0.15, 0.15, 0.15];
        
        fig1=findobj('type', 'figure', 'name', 'TSEMO Live Optimization Monitor');
        if isempty(fig1)
            fig1=figure('Name', 'TSEMO Live Optimization Monitor', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 5, fig_width, fig_height]);
        else
            figure(fig1);
        end
        clf;
        ax1=axes('Parent', fig1);
        hold(ax1, 'on');
        
        % Real-time 3D Scatter for live front tracking
        set(ax1, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'BoxStyle', 'full', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'ZColor', j_color, 'ZScale', 'log');
        scatter3(ax1, Y_stream_pareto(:, 1), Y_stream_pareto(:, 2), Y_stream_pareto(:, 3), 30, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'Current Pareto Front');
        scatter3(ax1, Y_stream_valid(:, 1), Y_stream_valid(:, 2), Y_stream_valid(:, 3), 15, [0.7, 0.7, 0.7], 'filled', 'MarkerFaceAlpha', 0.4, 'DisplayName', 'All Evaluated Points');
        view(ax1, 3);
        
        xlabel(ax1, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
        ylabel(ax1, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
        zlabel(ax1, 'Lost Product [\mug]', 'FontWeight', 'bold', 'Color', j_color);
        title(ax1, sprintf('Real-Time Pareto Front Evolution (Iteration %d/%d)', current_iteration, total_iterations_expected), 'FontWeight', 'bold', 'Color', j_color);
        grid(ax1, 'on');
        set(ax1, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
        lgd1=legend(ax1, 'Location', 'best');
        set(lgd1, 'FontSize', font_size-1, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');
        drawnow;
        
        fig2=findobj('type', 'figure', 'name', 'TSEMO Live Hypervolume Monitor');
        if isempty(fig2)
            fig2=figure('Name', 'TSEMO Live Hypervolume Monitor', 'Color', 'w', 'Units', 'centimeters', 'Position', [16.5, 5, fig_width, fig_height]);
        else
            figure(fig2);
        end
        clf;
        ax2=axes('Parent', fig2);
        hold(ax2, 'on');
        set(ax2, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color);
        plot(ax2, 1:current_iteration, hv_history_vector, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'MarkerEdgeColor', [0.8, 0.2, 0.2]);
        ylim(ax2, 'auto');
        xlabel(ax2, 'Algorithm Iteration', 'FontWeight', 'bold', 'Color', j_color);
        ylabel(ax2, 'Hypervolume Coverage (%)', 'FontWeight', 'bold', 'Color', j_color);
        title(ax2, sprintf('Hypervolume Convergence Profile (Iteration %d/%d)', current_iteration, total_iterations_expected), 'FontWeight', 'bold', 'Color', j_color);
        grid(ax2, 'on');
        set(ax2, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
        drawnow;
    end
end


%% --- TSEMO_V4.m Local Functions ---
function hv=hypervolume_3D(Yfront, r)
% The mex-file used follows the description of:
% 'K. Yang, M. Emmerich, A. Deutz and C. M. Fonseca. A
% Computing 3-D Expected Hypervolume Improvement and Related Integrals in
% Asymptotically Optimal Time.'
% Group website: http://liacs.leidenuniv.nl/~csmoda/index.php?page=code
AYfront=remove_points_above_reference(Yfront, r);
    if isempty(AYfront)
        hv=0;
    else
        normvec=min(AYfront, [], 1);
        A=AYfront-repmat(normvec, size(AYfront, 1), 1);
        A=A*diag(1./(r-normvec));
        A=-A+ones(size(A));
        A=sortrows(A, 3);
        hyp_percentage=hypervolume3D(A, [0,0,0], [1,1,1]);
        hv=prod(r-normvec)*hyp_percentage;
    end
end


function A=remove_points_above_reference(Afront, r)
% Clear candidates violating boundary constraints
[A, ~]=sortrows(Afront);
for p=1:size(Afront, 2)
    A=A(A(:, p)<=r(p), :);
end
end