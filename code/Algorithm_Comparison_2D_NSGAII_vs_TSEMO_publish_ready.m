% =========================================================================
% SCRIPT: Algorithm_Comparison_2D_NSGAII_vs_TSEMO.m
% AUTHOR: Georgios S. Mikedakis
% UNIVERSITY: National Technical University of Athens (NTUA)
% SCHOOL: School of Chemical Engineering
% SUPERVISOR: Prof. Haralambos Sarimveis
% CO-SUPERVISOR: Dr. Athanassios Nikolakopoulos
% DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
%                 (SSbD) Framework to MPC Tuning in Nanoparticle 
%                 Manufacturing using Bayesian Multi-objective Optimization
%
% DESCRIPTION: Unified comparative post-processing suite benchmarking 
% NSGA-II (GA) vs TS-EMO (BO) in 2D objective space. Evaluates mutual 
% dominance, extracts the global consolidated 2D Pareto front, performs 
% TOPSIS MCDM selection, computes dynamic hypervolume milestones, and 
% executes full computational time & surrogate overhead decomposition.
% =========================================================================
clear; clc; close all;

% Create unique output directory and start terminal logger
timestamp_str=char(datetime('now', 'Format', 'ddMM_HHmm'));
results_dir=fullfile(pwd, ['Results_2D_Comparison_', timestamp_str]);
if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end
diary(fullfile(results_dir, '2D_Terminal_Report_Log.txt'));


%% --- 1. File Configuration & Data Loading ---

% Source evaluation logs
hist_excel='dataset_raw.xlsx';
nsga2_excel='NSGAII_Streaming_Evaluations_2D_v5.xlsx';
tsemo_excel='TSEMO_Streaming_Evaluations_2D_v6.xlsx';

nsga2_log_files={'NSGAII_2D_Log_2107_0327_v1.txt', ...
                 'NSGAII_2D_Log_2207_2342_v2.txt', ...
                 'NSGAII_2D_Log_2307_1439_v3.txt', ...
                 'NSGAII_2D_Log_2407_1408_v4.txt', ...
                 'NSGAII_2D_Log_2407_2127_v5.txt'};
tsemo_log_files={'TSEMO_Direct_Log_0807_0528_v2.txt', ...
                 'TSEMO_Direct_Log_1007_0357_v3.txt', ...
                 'TSEMO_Direct_Log_1007_1222_v4.txt', ...
                 'TSEMO_Direct_Log_1107_0135_v5.txt', ...
                 'TSEMO_Direct_Log_1207_0036_v6.txt'};


% Load tables preserving original metadata structures
df_hist=readtable(hist_excel, 'PreserveVariableNames', true);
df_tsemo=readtable(tsemo_excel, 'PreserveVariableNames', true);
df_nsga2=readtable(nsga2_excel, 'PreserveVariableNames', true);

% Extract decision variables and objective functions
target_cols_X={'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'};
target_cols_Y={'CO2 [g]', 'E-factor [kg_waste/mg_product]'};
target_cols_all=[target_cols_X, target_cols_Y];

% Filter Historical Dataset
Y_hist_raw=df_hist{:, target_cols_Y};
valid_hist_idx=~isnan(Y_hist_raw(:, 1)) & ~isnan(Y_hist_raw(:, 2));
df_hist_valid=df_hist(valid_hist_idx, target_cols_all);
Y_hist=df_hist_valid{:, target_cols_Y};

% Filter TS-EMO Streaming Log
Y_tsemo_raw=df_tsemo{:, target_cols_Y};
valid_tsemo_idx=~isnan(Y_tsemo_raw(:, 1)) & ~isnan(Y_tsemo_raw(:, 2)) & Y_tsemo_raw(:, 1)<1e5;
df_tsemo_valid=df_tsemo(valid_tsemo_idx, target_cols_all);
df_tsemo_valid.Algorithm=repmat({'TS-EMO'}, size(df_tsemo_valid, 1), 1);
Y_tsemo=df_tsemo_valid{:, target_cols_Y};

% Filter NSGA-II Streaming Log
Y_nsga2_raw=df_nsga2{:, target_cols_Y};
valid_nsga2_idx=~isnan(Y_nsga2_raw(:, 1)) & ~isnan(Y_nsga2_raw(:, 2)) & Y_nsga2_raw(:, 1)<1e5;
df_nsga2_valid=df_nsga2(valid_nsga2_idx, target_cols_all);
df_nsga2_valid.Algorithm=repmat({'NSGA-II'}, size(df_nsga2_valid, 1), 1);
Y_nsga2=df_nsga2_valid{:, target_cols_Y};

% Extract Standalone 2D Pareto Fronts
idx_tsemo_pareto=paretofront(Y_tsemo);
df_tsemo_pareto=df_tsemo_valid(idx_tsemo_pareto, :);
Y_tsemo_pareto=Y_tsemo(idx_tsemo_pareto, :);

idx_nsga2_pareto=paretofront(Y_nsga2);
df_nsga2_pareto=df_nsga2_valid(idx_nsga2_pareto, :);
Y_nsga2_pareto=Y_nsga2(idx_nsga2_pareto, :);

num_tsemo_pareto=size(Y_tsemo_pareto, 1);
num_nsga2_pareto=size(Y_nsga2_pareto, 1);

% Parse iteration total execution times from TS-EMO logs
all_tsemo_iter_times=[];
for k=1:length(tsemo_log_files)
    if isfile(tsemo_log_files{k})
        raw_text=fileread(tsemo_log_files{k});
        time_tokens=regexp(raw_text, 'Iteration\s+HypImp\s+Time\(min\)\s*[\r\n]+\s*\d+\s+[\d\.\-eE]+\s+([\d\.\-eE]+)', 'tokens');
        if ~isempty(time_tokens)
            iter_times=cellfun(@(x)str2double(x{1}), time_tokens);
            all_tsemo_iter_times=[all_tsemo_iter_times; iter_times(:)];
        end
    end
end


%% --- 2. Mutual Dominance Cross-Check Engine ---

% Check TS-EMO points dominated by NSGA-II
tsemo_dom_by_nsga2=0;
for i=1:num_tsemo_pareto
    t_pt=Y_tsemo_pareto(i, :);
    for j=1:num_nsga2_pareto
        n_pt=Y_nsga2_pareto(j, :);
        if (n_pt(1)<=t_pt(1) && n_pt(2)<=t_pt(2)) && (n_pt(1)<t_pt(1) || n_pt(2)<t_pt(2))
            tsemo_dom_by_nsga2=tsemo_dom_by_nsga2+1;
            break;
        end
    end
end

% Check NSGA-II points dominated by TS-EMO
nsga2_dom_by_tsemo=0;
for j=1:num_nsga2_pareto
    n_pt=Y_nsga2_pareto(j, :);
    for i=1:num_tsemo_pareto
        t_pt=Y_tsemo_pareto(i, :);
        if (t_pt(1)<=n_pt(1) && t_pt(2)<=n_pt(2)) && (t_pt(1)<n_pt(1) || t_pt(2)<n_pt(2))
            nsga2_dom_by_tsemo=nsga2_dom_by_tsemo+1;
            break;
        end
    end
end


%% --- 3. Global Consolidated Pareto Front & Algorithm Contribution ---

df_hist_valid.Algorithm=repmat({'Historical Dataset'}, size(df_hist_valid, 1), 1);
df_all_combined=[df_hist_valid; df_tsemo_valid; df_nsga2_valid];
Y_all_combined=df_all_combined{:, target_cols_Y};

global_pareto_idx=paretofront(Y_all_combined);
df_global_pareto=df_all_combined(global_pareto_idx, :);

% Count contributions in the Global Consolidated Front
count_tsemo_global=sum(strcmp(df_global_pareto.Algorithm, 'TS-EMO'));
count_nsga2_global=sum(strcmp(df_global_pareto.Algorithm, 'NSGA-II'));
count_hist_global=sum(strcmp(df_global_pareto.Algorithm, 'Historical Dataset'));


%% --- 4. Post-Processing Calculations (TOPSIS, Hypervolume & Timing) ---

all_CO2=Y_all_combined(:, 1);
all_EF=Y_all_combined(:, 2);
CO2_global_min=min(all_CO2, [], 'omitnan');
CO2_global_max=max(all_CO2, [], 'omitnan');
EF_global_min=min(all_EF, [], 'omitnan');
EF_global_max=max(all_EF, [], 'omitnan');

% Global TOPSIS Normalization
Y_global_objs=df_global_pareto{:, target_cols_Y};
Y_norm=zeros(size(Y_global_objs));
Y_norm(:, 1)=(Y_global_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_norm(:, 2)=(Y_global_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);

w_co2=0.5;
w_ef=0.5;
D_plus=sqrt(w_co2*(Y_norm(:, 1)-0).^2+w_ef*(Y_norm(:, 2)-0).^2);
D_minus=sqrt(w_co2*(Y_norm(:, 1)-1).^2+w_ef*(Y_norm(:, 2)-1).^2);

df_global_pareto.TOPSIS_Score=D_minus./(D_plus+D_minus);
df_global_ranked=sortrows(df_global_pareto, 'TOPSIS_Score', 'descend');

% Standalone TOPSIS Selection (TS-EMO)
Y_tsemo_objs=df_tsemo_pareto{:, target_cols_Y};
Y_tsemo_norm=zeros(size(Y_tsemo_objs));
Y_tsemo_norm(:, 1)=(Y_tsemo_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_tsemo_norm(:, 2)=(Y_tsemo_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);
D_plus_tsemo=sqrt(w_co2*(Y_tsemo_norm(:, 1)-0).^2+w_ef*(Y_tsemo_norm(:, 2)-0).^2);
D_minus_tsemo=sqrt(w_co2*(Y_tsemo_norm(:, 1)-1).^2+w_ef*(Y_tsemo_norm(:, 2)-1).^2);
tsemo_topsis_scores=D_minus_tsemo./(D_plus_tsemo+D_minus_tsemo);
[~, best_tsemo_idx]=max(tsemo_topsis_scores);
Y_tsemo_topsis_winner=Y_tsemo_objs(best_tsemo_idx, :);

% Standalone TOPSIS Selection (NSGA-II)
Y_nsga2_objs=df_nsga2_pareto{:, target_cols_Y};
Y_nsga2_norm=zeros(size(Y_nsga2_objs));
Y_nsga2_norm(:, 1)=(Y_nsga2_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_nsga2_norm(:, 2)=(Y_nsga2_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);
D_plus_nsga2=sqrt(w_co2*(Y_nsga2_norm(:, 1)-0).^2+w_ef*(Y_nsga2_norm(:, 2)-0).^2);
D_minus_nsga2=sqrt(w_co2*(Y_nsga2_norm(:, 1)-1).^2+w_ef*(Y_nsga2_norm(:, 2)-1).^2);
nsga2_topsis_scores=D_minus_nsga2./(D_plus_nsga2+D_minus_nsga2);
[~, best_nsga2_idx]=max(nsga2_topsis_scores);
Y_nsga2_topsis_winner=Y_nsga2_objs(best_nsga2_idx, :);

% Export ranked table
writetable(df_global_ranked, fullfile(results_dir, 'Comparative_Global_2D_Pareto_TOPSIS.xlsx'));

% Sort Pareto Fronts for Visualization and Diversity
[~, sort_tsemo_idx]=sort(Y_tsemo_pareto(:, 1));
Y_tsemo_sorted=Y_tsemo_pareto(sort_tsemo_idx, :);

[~, sort_nsga2_idx]=sort(Y_nsga2_pareto(:, 1));
Y_nsga2_sorted=Y_nsga2_pareto(sort_nsga2_idx, :);

% --- Diversity & Uniformity Metrics (Schott, 1995; Deb et al., 2002) on Normalized Space ---
% 1. Schott Spacing Metric (S) - Front Uniformity
d_min_tsemo=zeros(num_tsemo_pareto, 1);
for i=1:num_tsemo_pareto
    diffs=abs(Y_tsemo_norm-Y_tsemo_norm(i, :));
    dist_vec=sum(diffs, 2);
    dist_vec(i)=Inf;
    d_min_tsemo(i)=min(dist_vec);
end
spacing_tsemo=sqrt(sum((d_min_tsemo-mean(d_min_tsemo)).^2)/(num_tsemo_pareto-1));

d_min_nsga2=zeros(num_nsga2_pareto, 1);
for j=1:num_nsga2_pareto
    diffs=abs(Y_nsga2_norm-Y_nsga2_norm(j, :));
    dist_vec=sum(diffs, 2);
    dist_vec(j)=Inf;
    d_min_nsga2(j)=min(dist_vec);
end
spacing_nsga2=sqrt(sum((d_min_nsga2-mean(d_min_nsga2)).^2)/(num_nsga2_pareto-1));

% 2. Deb Spread Metric (Delta) - Consecutive Diversity
[~, sort_tsemo_idx]=sort(Y_tsemo_norm(:, 1));
Y_tsemo_norm_sorted=Y_tsemo_norm(sort_tsemo_idx, :);
d_tsemo_consec=sqrt(sum(diff(Y_tsemo_norm_sorted).^2, 2));
d_mean_tsemo=mean(d_tsemo_consec);
delta_tsemo=sum(abs(d_tsemo_consec-d_mean_tsemo))/(length(d_tsemo_consec)*d_mean_tsemo);

[~, sort_nsga2_idx]=sort(Y_nsga2_norm(:, 1));
Y_nsga2_norm_sorted=Y_nsga2_norm(sort_nsga2_idx, :);
d_nsga2_consec=sqrt(sum(diff(Y_nsga2_norm_sorted).^2, 2));
d_mean_nsga2=mean(d_nsga2_consec);
delta_nsga2=sum(abs(d_nsga2_consec-d_mean_nsga2))/(length(d_nsga2_consec)*d_mean_nsga2);

% Hypervolume Trajectory Calculation
CO2_utopia=CO2_global_min;
CO2_nadir=CO2_global_max;
EF_utopia=EF_global_min;
EF_nadir=EF_global_max;
hv_ref=[1.05, 1.05];

% TS-EMO Dynamic Hypervolume
total_rows_tsemo=size(df_tsemo, 1);
evals_tsemo_vector=30:3:total_rows_tsemo;
hv_tsemo=zeros(1, length(evals_tsemo_vector));
Y_tsemo_all=df_tsemo{:, target_cols_Y};

for c=1:length(evals_tsemo_vector)
    idx=evals_tsemo_vector(c);
    Y_snap=Y_tsemo_all(1:idx, :);
    v_idx=~isnan(Y_snap(:, 1)) & ~isnan(Y_snap(:, 2)) & Y_snap(:, 1)<1e5;
    Y_snap_v=Y_snap(v_idx, :);
    f_idx=paretofront(Y_snap_v);
    Y_p=Y_snap_v(f_idx, :);
    
    Y_scaled=zeros(size(Y_p));
    Y_scaled(:, 1)=(Y_p(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
    Y_scaled(:, 2)=(Y_p(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
    
    abs_hv=hypervolume_2D_local(Y_scaled, hv_ref);
    hv_tsemo(c)=(abs_hv/prod(hv_ref))*100;
end

% NSGA-II Dynamic Hypervolume
total_rows_nsga2=size(df_nsga2, 1);
pop_size=30;
total_gens_nsga2=floor(total_rows_nsga2/pop_size);
evals_nsga2_vector=round(linspace(pop_size, total_rows_nsga2, total_gens_nsga2));
hv_nsga2=zeros(1, total_gens_nsga2);
Y_nsga2_all=df_nsga2{:, target_cols_Y};

for g=1:length(evals_nsga2_vector)
    idx=round(evals_nsga2_vector(g));
    Y_snap=Y_nsga2_all(1:idx, :);
    v_idx=~isnan(Y_snap(:, 1)) & ~isnan(Y_snap(:, 2)) & Y_snap(:, 1)<1e5;
    Y_snap_v=Y_snap(v_idx, :);
    f_idx=paretofront(Y_snap_v);
    Y_p=Y_snap_v(f_idx, :);
    
    Y_scaled=zeros(size(Y_p));
    Y_scaled(:, 1)=(Y_p(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
    Y_scaled(:, 2)=(Y_p(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
    
    abs_hv=hypervolume_2D_local(Y_scaled, hv_ref);
    hv_nsga2(g)=(abs_hv/prod(hv_ref))*100;
end


%% --- 5. Computational Time & Kernel Overhead Decomposition ---
% Extract Exec_Time columns
exec_col_tsemo=find(contains(df_tsemo.Properties.VariableNames, 'Exec_Time'), 1);
raw_exec_tsemo=df_tsemo{:, exec_col_tsemo};

exec_col_nsga2=find(contains(df_nsga2.Properties.VariableNames, 'Exec_Time'), 1);
raw_exec_nsga2=df_nsga2{:, exec_col_nsga2};

% Discard initial 30 seed points for TS-EMO iterations
n_seed=30;
batch_size=3;
bo_exec_times=raw_exec_tsemo(n_seed+1:end);

num_tsemo_iters=min(length(all_tsemo_iter_times), floor(length(bo_exec_times)/batch_size));
bo_exec_times=bo_exec_times(1:num_tsemo_iters*batch_size);
t_total_iter=all_tsemo_iter_times(1:num_tsemo_iters);

% TS-EMO parallel batch simulation time
batch_sim_matrix=reshape(bo_exec_times, batch_size, num_tsemo_iters);
t_sim_raw=max(batch_sim_matrix, [], 1)';
t_sim_cpu_total=sum(batch_sim_matrix, 1)';
t_sim_wall=min(t_sim_raw, t_total_iter);
t_kernel_overhead=t_total_iter-t_sim_wall;

pct_sim_iter=(t_sim_wall./t_total_iter)*100;
pct_kernel_iter=(t_kernel_overhead./t_total_iter)*100;

total_algo_time_min=sum(t_total_iter);
total_sim_wall_min=sum(t_sim_wall);
total_kernel_time_min=sum(t_kernel_overhead);
total_sim_cpu_min=sum(t_sim_cpu_total);

overall_pct_sim=(total_sim_wall_min/total_algo_time_min)*100;
overall_pct_kernel=(total_kernel_time_min/total_algo_time_min)*100;

iter_indices=(1:num_tsemo_iters)';
tsemo_evals_timing_vec=n_seed+(1:num_tsemo_iters)*batch_size;
tsemo_cum_hours=cumsum(t_total_iter)/60;

% Parse true NSGA-II generation wall-clock timestamps across logs
nsga2_cum_hours=[];
cum_offset_hours=0;

for k=1:length(nsga2_log_files)
    if isfile(nsga2_log_files{k})
        raw_nsga2_text=fileread(nsga2_log_files{k});
        start_token=regexp(raw_nsga2_text, '\[(\d{2}-[A-Za-z]{3}-\d{4}\s+\d{2}:\d{2}:\d{2})\]\s+<strong>Logging started', 'tokens');
        gen_tokens=regexp(raw_nsga2_text, '\[(\d{2}-[A-Za-z]{3}-\d{4}\s+\d{2}:\d{2}:\d{2})\]\s+<strong>NSGA-II GENERATION\s+(\d+)', 'tokens');
        
        if ~isempty(start_token) && ~isempty(gen_tokens)
            t_start_nsga2=datetime(start_token{1}{1}, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss');
            n_gens_in_log=length(gen_tokens);
            log_gen_hours=zeros(n_gens_in_log, 1);
            
            for g=1:n_gens_in_log
                t_gen_g=datetime(gen_tokens{g}{1}, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss');
                log_gen_hours(g)=cum_offset_hours+hours(t_gen_g-t_start_nsga2);
            end
            nsga2_cum_hours=[nsga2_cum_hours; log_gen_hours];
            cum_offset_hours=nsga2_cum_hours(end);
        end
    end
end

if ~isempty(nsga2_cum_hours)
    n_gens_logged=length(nsga2_cum_hours);
    total_rows_nsga2=size(df_nsga2, 1);
    nsga2_evals_timing_vec=round(linspace(pop_size, total_rows_nsga2, n_gens_logged))';
else
    n_nsga2_batches=floor(length(raw_exec_nsga2)/batch_size);
    nsga2_batch_matrix=reshape(raw_exec_nsga2(1:n_nsga2_batches*batch_size), batch_size, n_nsga2_batches);
    nsga2_batch_wall=max(nsga2_batch_matrix, [], 1)';
    nsga2_evals_timing_vec=(1:n_nsga2_batches)*batch_size;
    nsga2_cum_hours=cumsum(nsga2_batch_wall)/60;
end
total_nsga2_sim_cpu_min=sum(raw_exec_nsga2);

% Hypervolume Milestone Tracker (Standard Milestones + Exact NSGA-II Target)
hv_thresholds=[85, 90, 95, 96, 97, max(hv_nsga2)];
milestone_summary=cell(length(hv_thresholds), 7);

for t=1:length(hv_thresholds)
    th=hv_thresholds(t);
    
    % Format milestone label cleanly
    if t==length(hv_thresholds)
        m_label=sprintf('Target: NSGA-II Max (%.2f%%)', th);
    else
        m_label=sprintf('HV >= %d%%', th);
    end
    
    % TS-EMO hit
    t_hit=find(hv_tsemo>=th, 1, 'first');
    if ~isempty(t_hit)
        e_tsemo=evals_tsemo_vector(t_hit);
        t_tsemo_idx=find(tsemo_evals_timing_vec>=e_tsemo, 1, 'first');
        time_tsemo=tsemo_cum_hours(t_tsemo_idx);
    else
        e_tsemo=NaN;
        time_tsemo=NaN;
    end
    
    % NSGA-II hit
    n_hit=find(hv_nsga2>=th, 1, 'first');
    if ~isempty(n_hit)
        e_nsga2=evals_nsga2_vector(n_hit);
        n_nsga2_idx=find(nsga2_evals_timing_vec>=e_nsga2, 1, 'first');
        time_nsga2=nsga2_cum_hours(n_nsga2_idx);
    else
        e_nsga2=NaN;
        time_nsga2=NaN;
    end
    
    eval_speed_up=e_nsga2/e_tsemo;
    time_speed_up=time_nsga2/time_tsemo;
    
    milestone_summary(t, :)=[{m_label}, {e_nsga2}, {time_nsga2}, ...
                              {e_tsemo}, {time_tsemo}, {eval_speed_up}, {time_speed_up}];
end

df_milestones=cell2table(milestone_summary, 'VariableNames', ...
    {'Milestone', 'NSGAII_Evals', 'NSGAII_Time_h', 'TSEMO_Evals', 'TSEMO_Time_h', 'Eval_Speed_up', 'Time_Speed_up'});

% Detailed TS-EMO breakdown table
df_tsemo_breakdown=table(iter_indices, tsemo_evals_timing_vec', t_total_iter, t_sim_wall, t_kernel_overhead, pct_sim_iter, pct_kernel_iter, ...
    'VariableNames', {'Iteration', 'Total_Evals', 'Total_Time_min', 'Sim_Wall_min', 'Kernel_Overhead_min', 'Sim_Share_pct', 'Kernel_Share_pct'});


%% --- 6. Terminal Performance Report ---

fprintf('\n========================================================================================\n');
fprintf('        UNIFIED ALGORITHM COMPARISON REPORT: NSGA-II (GA) vs TS-EMO (BO) 2D             \n');
fprintf('========================================================================================\n');
fprintf('Standalone NSGA-II 2D Pareto Points : %d\n', num_nsga2_pareto);
fprintf('Standalone TS-EMO 2D Pareto Points  : %d\n', num_tsemo_pareto);
fprintf('----------------------------------------------------------------------------------------\n');
fprintf('NSGA-II points dominated by TS-EMO  : %d (%.2f%%)\n', nsga2_dom_by_tsemo, (nsga2_dom_by_tsemo/num_nsga2_pareto)*100);
fprintf('TS-EMO points dominated by NSGA-II  : %d (%.2f%%)\n', tsemo_dom_by_nsga2, (tsemo_dom_by_nsga2/num_tsemo_pareto)*100);
fprintf('========================================================================================\n');
fprintf('GLOBAL CONSOLIDATED PARETO FRONT BREAKDOWN (Total: %d points)\n', size(df_global_pareto, 1));
fprintf('  • NSGA-II Contributions           : %d (%.2f%%)\n', count_nsga2_global, (count_nsga2_global/size(df_global_pareto, 1))*100);
fprintf('  • TS-EMO Contributions            : %d (%.2f%%)\n', count_tsemo_global, (count_tsemo_global/size(df_global_pareto, 1))*100);
fprintf('  • Historical Dataset              : %d (%.2f%%)\n', count_hist_global, (count_hist_global/size(df_global_pareto, 1))*100);
fprintf('========================================================================================\n');
fprintf('HYPERVOLUME CONVERGENCE & COMPUTATIONAL SPEED-UP MILESTONES:\n\n');
disp(df_milestones);
fprintf('----------------------------------------------------------------------------------------\n');
fprintf('FRONT DIVERSITY & COVERAGE METRICS:\n');
fprintf('  • NSGA-II Spacing (Schott S)      : %.4f\n', spacing_nsga2);
fprintf('  • TS-EMO Spacing (Schott S)       : %.4f\n', spacing_tsemo);
fprintf('  • NSGA-II Spread (Deb Delta)      : %.4f\n', delta_nsga2);
fprintf('  • TS-EMO Spread (Deb Delta)       : %.4f\n', delta_tsemo);
fprintf('  • Final NSGA-II Hypervolume       : %.2f%%\n', max(hv_nsga2));
fprintf('  • Final TS-EMO Hypervolume        : %.2f%%\n', max(hv_tsemo));
fprintf('========================================================================================\n');
fprintf('COMPUTATIONAL TIME DECOMPOSITION & OVERHEAD:\n');
fprintf('  • NSGA-II Total Wall-Clock Time   : %6.2f hours (%d evals)\n', nsga2_cum_hours(end), nsga2_evals_timing_vec(end));
fprintf('    - Cumulative CPU Sim Effort     : %6.2f hours (All workers summed)\n', total_nsga2_sim_cpu_min/60);
fprintf('  • TS-EMO Total Wall-Clock Time    : %6.2f hours (%d evals)\n', total_algo_time_min/60, tsemo_evals_timing_vec(end));
fprintf('    - Pure Simulation Wall Time     : %6.2f hours (%5.2f%%)\n', total_sim_wall_min/60, overall_pct_sim);
fprintf('    - GP Kernel Overhead            : %6.2f hours (%5.2f%% | Min: %.2f min, Mean: %.2f min, Max: %.2f min per batch)\n', total_kernel_time_min/60, overall_pct_kernel, min(t_kernel_overhead), mean(t_kernel_overhead), max(t_kernel_overhead));
fprintf('    - Cumulative CPU Sim Effort     : %6.2f hours (All workers summed)\n', total_sim_cpu_min/60);
fprintf('  • Overall Wall-Clock Speed-up     : %.2fx\n', nsga2_cum_hours(end)/tsemo_cum_hours(end));
fprintf('========================================================================================\n');
fprintf('TOP 5 OPTIMAL COMPROMISE TUNINGS (Ranked by TOPSIS):\n\n');
disp(df_global_ranked(1:min(5, size(df_global_ranked, 1)), [target_cols_all, {'Algorithm', 'TOPSIS_Score'}]));

% Export tables to results directory
writetable(df_milestones, fullfile(results_dir, 'Comparative_2D_Milestones_Speed_up.xlsx'));
writetable(df_tsemo_breakdown, fullfile(results_dir, 'TSEMO_2D_Detailed_Kernel_Time_Breakdown.xlsx'));


%% --- 7. Publication-Ready Visualizations ---
j_color=[0.15, 0.15, 0.15];

% --- PLOT 1: Comparative Hypervolume Convergence Profile ---
fig1=figure('Name', '2D Hypervolume Convergence', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 15, 16.5, 11.5]);
ax1=axes('Parent', fig1);
hold(ax1, 'on'); box(ax1, 'on'); grid(ax1, 'on');
set(ax1, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax1, evals_nsga2_vector, hv_nsga2, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II (Genetic Algorithm)');
plot(ax1, evals_tsemo_vector, hv_tsemo, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO (Bayesian Optimization)');
xline(ax1, evals_tsemo_vector(end), '--', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 1.2, 'DisplayName', 'TS-EMO Plateau Stop');
xlabel(ax1, 'Total Function Evaluations', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax1, 'Hypervolume Coverage (%)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax1, '2D Sample Efficiency & Convergence Speed', 'FontWeight', 'bold', 'Color', j_color);
all_hv=[hv_tsemo, hv_nsga2];
min_hv=min(all_hv);
max_hv=max(all_hv);
hv_span=max_hv-min_hv;
y_min=max(0, min_hv-0.10*hv_span);
y_max=min(100, max_hv+0.10*hv_span);
ylim(ax1, [y_min, y_max]);
lgd1=legend(ax1, 'Location', 'southeast');
set(lgd1, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');

% --- PLOT 2: Direct 2D Pareto Front Comparison ---
fig2=figure('Name', '2D Pareto Front Comparison', 'Color', 'w', 'Units', 'centimeters', 'Position', [17.5, 15, 16.5, 11.5]);
ax2=axes('Parent', fig2);
hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
set(ax2, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
scatter(ax2, Y_hist(:, 1), Y_hist(:, 2), 12, [0.85, 0.85, 0.85], 'filled', 'MarkerFaceAlpha', 0.3, 'DisplayName', 'Historical Dataset');
plot(ax2, Y_nsga2_sorted(:, 1), Y_nsga2_sorted(:, 2), '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2.2, 'MarkerSize', 6, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II Pareto Front');
plot(ax2, Y_tsemo_sorted(:, 1), Y_tsemo_sorted(:, 2), '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2.2, 'MarkerSize', 6, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO Pareto Front');
scatter(ax2, Y_nsga2_topsis_winner(1), Y_nsga2_topsis_winner(2), 120, 'p', 'MarkerFaceColor', [0.8, 0.2, 0.2], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'NSGA-II TOPSIS Winner');
scatter(ax2, Y_tsemo_topsis_winner(1), Y_tsemo_topsis_winner(2), 120, 'p', 'MarkerFaceColor', [0.1, 0.4, 0.8], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'TS-EMO TOPSIS Winner');
xlabel(ax2, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax2, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
%title(ax2, '2D Pareto Front Comparison: NSGA-II vs TS-EMO', 'FontWeight', 'bold', 'Color', j_color);
lgd2=legend(ax2, 'Location', 'best');
set(lgd2, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');

% --- PLOT 3: Zoomed 2D Pareto Front Comparison ---
fig3=figure('Name', '2D Pareto Front Comparison (Zoomed)', 'Color', 'w', 'Units', 'centimeters', 'Position', [34, 15, 16.5, 11.5]);
ax3=axes('Parent', fig3);
hold(ax3, 'on'); box(ax3, 'on'); grid(ax3, 'on');
set(ax3, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
scatter(ax3, Y_hist(:, 1), Y_hist(:, 2), 12, [0.85, 0.85, 0.85], 'filled', 'MarkerFaceAlpha', 0.3, 'DisplayName', 'Historical Dataset');
plot(ax3, Y_nsga2_sorted(:, 1), Y_nsga2_sorted(:, 2), '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2.2, 'MarkerSize', 6, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II Pareto Front');
plot(ax3, Y_tsemo_sorted(:, 1), Y_tsemo_sorted(:, 2), '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2.2, 'MarkerSize', 6, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO Pareto Front');
scatter(ax3, Y_nsga2_topsis_winner(1), Y_nsga2_topsis_winner(2), 120, 'p', 'MarkerFaceColor', [0.8, 0.2, 0.2], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'NSGA-II TOPSIS Winner');
scatter(ax3, Y_tsemo_topsis_winner(1), Y_tsemo_topsis_winner(2), 120, 'p', 'MarkerFaceColor', [0.1, 0.4, 0.8], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'TS-EMO TOPSIS Winner');
xlim(ax3, [-10, 85]); ylim(ax3, [15.5, 19.5]);
xlabel(ax3, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax3, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
%title(ax3, '2D Pareto Front Comparison: NSGA-II vs TS-EMO (Zoomed)', 'FontWeight', 'bold', 'Color', j_color);
lgd3=legend(ax3, 'Location', 'best');
set(lgd3, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');

% --- PLOT 4: Global Consolidated Front & TOPSIS Champion Selection ---
Y_global_ranked_objs=df_global_ranked{:, target_cols_Y};
Y_topsis_winner=Y_global_ranked_objs(1, :);
[~, sort_glob_idx]=sort(Y_global_ranked_objs(:, 1));
Y_glob_sorted=Y_global_ranked_objs(sort_glob_idx, :);
fig4=figure('Name', '2D Global Consolidated Pareto Front & TOPSIS Winner', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 1.5, 16.5, 11.5]);
ax4=axes('Parent', fig4);
hold(ax4, 'on'); box(ax4, 'on'); grid(ax4, 'on');
set(ax4, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
scatter(ax4, Y_hist(:, 1), Y_hist(:, 2), 12, [0.85, 0.85, 0.85], 'filled', 'MarkerFaceAlpha', 0.3, 'DisplayName', 'Historical Dataset');
scatter(ax4, Y_nsga2_pareto(:, 1), Y_nsga2_pareto(:, 2), 35, [0.8, 0.2, 0.2], 'filled', 'MarkerFaceAlpha', 0.6, 'DisplayName', 'Standalone NSGA-II');
scatter(ax4, Y_tsemo_pareto(:, 1), Y_tsemo_pareto(:, 2), 35, [0.1, 0.4, 0.8], 'filled', 'MarkerFaceAlpha', 0.6, 'DisplayName', 'Standalone TS-EMO');
plot(ax4, Y_glob_sorted(:, 1), Y_glob_sorted(:, 2), '-k', 'LineWidth', 2.5, 'DisplayName', 'Global Consolidated Front');
scatter(ax4, Y_topsis_winner(1), Y_topsis_winner(2), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'DisplayName', 'TOPSIS Winner');
xlabel(ax4, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax4, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
%title(ax4, 'Global Consolidated Pareto Front', 'FontWeight', 'bold', 'FontSize', 11, 'Color', j_color);
lgd4=legend(ax4, 'Location', 'best');
set(lgd4, 'TextColor', j_color, 'Color', 'w', 'EdgeColor', [0.8, 0.8, 0.8], 'FontSize', 10);


% --- PLOT 5: Zoomed Global Consolidated Front & TOPSIS Champion Selection ---
fig5=figure('Name', '2D Global Consolidated Pareto Front & TOPSIS Winner (Zoomed)', 'Color', 'w', 'Units', 'centimeters', 'Position', [17.5, 1.5, 16.5, 11.5]);
ax5=axes('Parent', fig5);
hold(ax5, 'on'); box(ax5, 'on'); grid(ax5, 'on');
set(ax5, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
is_nsga2=strcmp(df_global_pareto.Algorithm, 'NSGA-II');
is_tsemo=strcmp(df_global_pareto.Algorithm, 'TS-EMO');
is_hist=strcmp(df_global_pareto.Algorithm, 'Historical Dataset');
Y_cons_nsga2=df_global_pareto{is_nsga2, target_cols_Y};
Y_cons_tsemo=df_global_pareto{is_tsemo, target_cols_Y};
Y_cons_hist=df_global_pareto{is_hist, target_cols_Y};
plot(ax5, Y_glob_sorted(:, 1), Y_glob_sorted(:, 2), '-k', 'LineWidth', 2.0, 'DisplayName', 'Global Consolidated Front');
if ~isempty(Y_cons_hist)
    scatter(ax5, Y_cons_hist(:, 1), Y_cons_hist(:, 2), 35, [0.55, 0.55, 0.55], 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, 'DisplayName', 'Historical Dataset (Pareto)');
end
scatter(ax5, Y_cons_nsga2(:, 1), Y_cons_nsga2(:, 2), 40, [0.8, 0.2, 0.2], 's', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, 'DisplayName', 'NSGA-II (Pareto)');
scatter(ax5, Y_cons_tsemo(:, 1), Y_cons_tsemo(:, 2), 40, [0.1, 0.4, 0.8], 'o', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.5, 'DisplayName', 'TS-EMO (Pareto)');
scatter(ax5, Y_topsis_winner(1), Y_topsis_winner(2), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.5, 'DisplayName', 'TOPSIS Winner');
xlim(ax5, [-10, 85]); ylim(ax5, [15.5, 19.5]);
xlabel(ax5, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax5, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
%title(ax5, 'Global Consolidated 2D Pareto Front (Zoomed)', 'FontWeight', 'bold', 'FontSize', 11, 'Color', j_color);
lgd5=legend(ax5, 'Location', 'best');
set(lgd5, 'TextColor', j_color, 'Color', 'w', 'EdgeColor', [0.8, 0.8, 0.8], 'FontSize', 10);


% --- PLOT 6: Direct Wall-Clock Time Comparison (NSGA-II vs TS-EMO) ---
fig6=figure('Name', '2D Wall-Clock Time Comparison', 'Color', 'w', 'Units', 'centimeters', 'Position', [34, 1.5, 16.5, 11.5]);
ax6=axes('Parent', fig6);
hold(ax6, 'on'); box(ax6, 'on'); grid(ax6, 'on');
set(ax6, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax6, nsga2_evals_timing_vec, nsga2_cum_hours, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2.0, 'MarkerSize', 4, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II (GA)');
plot(ax6, tsemo_evals_timing_vec, tsemo_cum_hours, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2.0, 'MarkerSize', 4, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO (BO)');
xlabel(ax6, 'Total Function Evaluations', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax6, 'Cumulative Wall-Clock Time (h)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax6, '2D Computational Time Scaling vs Evaluations', 'FontWeight', 'bold', 'Color', j_color);
lgd6=legend(ax6, 'Location', 'northwest');
set(lgd6, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


% --- PLOT 7: TS-EMO Computational Effort Decomposition ---
fig7=figure('Name', '2D TS-EMO Cumulative Time Breakdown', 'Color', 'w', 'Units', 'centimeters', 'Position', [50.5, 1.5, 16.5, 11.5]);
ax7=axes('Parent', fig7);
hold(ax7, 'on'); box(ax7, 'on'); grid(ax7, 'on');
set(ax7, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax7, iter_indices, cumsum(t_total_iter)/60, '-k', 'LineWidth', 2.2, 'DisplayName', 'Total Algorithm Time');
plot(ax7, iter_indices, cumsum(t_sim_wall)/60, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 1.8, 'MarkerSize', 4, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'Simulation Time');
plot(ax7, iter_indices, cumsum(t_kernel_overhead)/60, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 1.8, 'MarkerSize', 4, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'GP Kernel Overhead');
xlabel(ax7, 'TS-EMO Iteration', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax7, 'Cumulative Wall-Clock Time (h)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax7, 'TS-EMO Computational Effort Decomposition', 'FontWeight', 'bold', 'Color', j_color);
lgd7=legend(ax7, 'Location', 'northwest');
set(lgd7, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


%% --- 8. Save Visualizations and Finalize Logging ---
disp('Saving publication-ready figures to results directory...');

% Export Figure 1: Hypervolume Convergence
savefig(fig1, fullfile(results_dir, 'Fig1_2D_Hypervolume_Convergence.fig'));
exportgraphics(fig1, fullfile(results_dir, 'Fig1_2D_Hypervolume_Convergence.png'), 'Resolution', 300);

% Export Figure 2: Standalone 2D Pareto Front Comparison
savefig(fig2, fullfile(results_dir, 'Fig2_2D_Pareto_Front_Comparison.fig'));
exportgraphics(fig2, fullfile(results_dir, 'Fig2_2D_Pareto_Front_Comparison.png'), 'Resolution', 300);

% Export Figure 3: Zoomed Standalone Pareto Front Comparison
savefig(fig3, fullfile(results_dir, 'Fig3_2D_Pareto_Front_Comparison_Zoomed.fig'));
exportgraphics(fig3, fullfile(results_dir, 'Fig3_2D_Pareto_Front_Comparison_Zoomed.png'), 'Resolution', 300);

% Export Figure 4: Global Consolidated Front
savefig(fig4, fullfile(results_dir, 'Fig4_2D_Global_Consolidated_Front.fig'));
exportgraphics(fig4, fullfile(results_dir, 'Fig4_2D_Global_Consolidated_Front.png'), 'Resolution', 300);

% Export Figure 5: Zoomed Global Consolidated Front
savefig(fig5, fullfile(results_dir, 'Fig5_2D_Global_Consolidated_Front_Zoomed.fig'));
exportgraphics(fig5, fullfile(results_dir, 'Fig5_2D_Global_Consolidated_Front_Zoomed.png'), 'Resolution', 300);

% Export Figure 6: Wall-Clock Time Comparison
savefig(fig6, fullfile(results_dir, 'Fig6_2D_Time_Comparison_NSGAII_vs_TSEMO.fig'));
exportgraphics(fig6, fullfile(results_dir, 'Fig6_2D_Time_Comparison_NSGAII_vs_TSEMO.png'), 'Resolution', 300);

% Export Figure 7: TS-EMO Computational Time Decomposition
savefig(fig7, fullfile(results_dir, 'Fig7_2D_TSEMO_Cumulative_Time_Decomposition.fig'));
exportgraphics(fig7, fullfile(results_dir, 'Fig7_2D_TSEMO_Cumulative_Time_Decomposition.png'), 'Resolution', 300);

fprintf('All 2D figures and reports saved successfully in: %s\n', results_dir);
diary off;

% Strip HTML tags from terminal log file
log_filepath=fullfile(results_dir, '2D_Terminal_Report_Log.txt');
if isfile(log_filepath)
    clean_txt=regexprep(fileread(log_filepath), '</?strong>', '');
    fid=fopen(log_filepath, 'w');
    fwrite(fid, clean_txt);
    fclose(fid);
end


%% --- LOCAL FUNCTIONS ---

function hv=hypervolume_2D_local(Yfront, r)
    AYfront=remove_points_above_ref_local(Yfront, r);
    if isempty(AYfront)
        hv=0;
    else
        normvec=min(AYfront, [], 1);
        A=AYfront-repmat(normvec, size(AYfront, 1), 1);
        A=A*diag(1./(r-normvec));
        A=-A+ones(size(A));
        A=sortrows(A, 2);
        hyp_percentage=hypervolume2D(A, [0, 0]);
        hv=prod(r-normvec)*hyp_percentage;
    end
end

function A=remove_points_above_ref_local(Afront, r)
    [A, ~]=sortrows(Afront);
    for p=1:size(Afront, 2)
        A=A(A(:, p)<=r(p), :);
    end
end