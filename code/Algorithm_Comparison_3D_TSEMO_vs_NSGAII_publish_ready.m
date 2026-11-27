% =========================================================================
% SCRIPT: Algorithm_Comparison_3D_TSEMO_vs_NSGAII.m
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
% NSGA-II (GA) vs TS-EMO (BO) in 3D objective space. Evaluates mutual 
% dominance, extracts the global consolidated 3D Pareto front, performs 
% 3D TOPSIS MCDM selection, computes dynamic hypervolume milestones, and 
% executes full computational time & surrogate overhead decomposition.
% =========================================================================
clear; clc; close all;

% Create unique output directory and start terminal logger
timestamp_str=char(datetime('now', 'Format', 'ddMM_HHmm'));
results_dir=fullfile(pwd, ['Results_3D_Comparison_', timestamp_str]);
if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end
diary(fullfile(results_dir, '3D_Terminal_Report_Log.txt'));


%% --- 1. File Configuration & Data Loading ---

% Source evaluation logs
hist_excel='dataset_raw.xlsx';
tsemo_excel='TSEMO_Streaming_Evaluations_3D_v8.xlsx';
nsga2_excel='NSGAII_Streaming_Evaluations_3D_v1.xlsx';

tsemo_log_files={'TSEMO_Direct_Log_1207_2146_3D_v1.txt', ...
                 'TSEMO_Direct_Log_1307_1237_3D_v2.txt', ...
                 'TSEMO_Direct_Log_1407_2147_3D_v3.txt', ...
                 'TSEMO_Direct_Log_1507_1009_3D_v4.txt', ...
                 'TSEMO_Direct_Log_1507_2341_3D_v5.txt', ...
                 'TSEMO_Direct_Log_1707_0011_3D_v6.txt', ...
                 'TSEMO_Direct_Log_1707_2314_3D_v7.txt', ...
                 'TSEMO_Direct_Log_1907_1243_3D_v8.txt'};
nsga2_log_file='NSGAII_3D_Log_3007_1457.txt';

% Load tables preserving original metadata structures
df_hist=readtable(hist_excel, 'PreserveVariableNames', true);
df_tsemo=readtable(tsemo_excel, 'PreserveVariableNames', true);
df_nsga2=readtable(nsga2_excel, 'PreserveVariableNames', true);

% Extract decision variables, 3D objective functions, and metadata
target_cols_X={'Q', 'r1', 'r2', 'r3', 'r4', 'r5', 'r6'};
lp_col_name=df_tsemo.Properties.VariableNames{contains(df_tsemo.Properties.VariableNames, 'Lost Product')};
target_cols_Y={'CO2 [g]', 'E-factor [kg_waste/mg_product]', lp_col_name};
target_cols_meta={'Admissibility Status'};
target_cols_all=[target_cols_X, target_cols_Y, target_cols_meta];

% Filter Historical Dataset
Y_hist_raw=df_hist{:, target_cols_Y};
valid_hist_idx=~isnan(Y_hist_raw(:, 1)) & ~isnan(Y_hist_raw(:, 2)) & ~isnan(Y_hist_raw(:, 3));
df_hist_valid=df_hist(valid_hist_idx, target_cols_all);
Y_hist=df_hist_valid{:, target_cols_Y};

% Filter TS-EMO Streaming Log
Y_tsemo_raw=df_tsemo{:, target_cols_Y};
valid_tsemo_idx=~isnan(Y_tsemo_raw(:, 1)) & ~isnan(Y_tsemo_raw(:, 2)) & ~isnan(Y_tsemo_raw(:, 3)) & Y_tsemo_raw(:, 1)<1e5;
df_tsemo_valid=df_tsemo(valid_tsemo_idx, target_cols_all);
df_tsemo_valid.Algorithm=repmat({'TS-EMO'}, size(df_tsemo_valid, 1), 1);
Y_tsemo=df_tsemo_valid{:, target_cols_Y};

% Filter NSGA-II Streaming Log
Y_nsga2_raw=df_nsga2{:, target_cols_Y};
valid_nsga2_idx=~isnan(Y_nsga2_raw(:, 1)) & ~isnan(Y_nsga2_raw(:, 2)) & ~isnan(Y_nsga2_raw(:, 3)) & Y_nsga2_raw(:, 1)<1e5;
df_nsga2_valid=df_nsga2(valid_nsga2_idx, target_cols_all);
df_nsga2_valid.Algorithm=repmat({'NSGA-II'}, size(df_nsga2_valid, 1), 1);
Y_nsga2=df_nsga2_valid{:, target_cols_Y};

% Extract Standalone 3D Pareto Fronts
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
        if (n_pt(1)<=t_pt(1) && n_pt(2)<=t_pt(2) && n_pt(3)<=t_pt(3)) && ...
           (n_pt(1)<t_pt(1) || n_pt(2)<t_pt(2) || n_pt(3)<t_pt(3))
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
        if (t_pt(1)<=n_pt(1) && t_pt(2)<=n_pt(2) && t_pt(3)<=n_pt(3)) && ...
           (t_pt(1)<n_pt(1) || t_pt(2)<n_pt(2) || t_pt(3)<n_pt(3))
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
all_LP=Y_all_combined(:, 3);
CO2_global_min=min(all_CO2, [], 'omitnan');
CO2_global_max=max(all_CO2, [], 'omitnan');
EF_global_min=min(all_EF, [], 'omitnan');
EF_global_max=max(all_EF, [], 'omitnan');
LP_global_min=min(all_LP, [], 'omitnan');
LP_global_max=max(all_LP, [], 'omitnan');

% Global min-max bounds derived across the comprehensive evaluated pool (D_combined)
% to establish an absolute, invariant objective coordinate frame across all algorithms.
Y_global_objs=df_global_pareto{:, target_cols_Y};
Y_norm=zeros(size(Y_global_objs));
Y_norm(:, 1)=(Y_global_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_norm(:, 2)=(Y_global_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);
Y_norm(:, 3)=(Y_global_objs(:, 3)-LP_global_min)/(LP_global_max-LP_global_min);

% Global TOPSIS - Equal Weights (1/3, 1/3, 1/3)
w_co2_eq=1/3;
w_ef_eq=1/3;
w_lp_eq=1/3;
D_plus_eq=sqrt(w_co2_eq*(Y_norm(:, 1)-0).^2+w_ef_eq*(Y_norm(:, 2)-0).^2+w_lp_eq*(Y_norm(:, 3)-0).^2);
D_minus_eq=sqrt(w_co2_eq*(Y_norm(:, 1)-1).^2+w_ef_eq*(Y_norm(:, 2)-1).^2+w_lp_eq*(Y_norm(:, 3)-1).^2);
df_global_pareto.TOPSIS_Score_Equal=D_minus_eq./(D_plus_eq+D_minus_eq);

% Global TOPSIS - Revised Weights
w_lp_rev=0.75;
w_co2_rev=(1-w_lp_rev)/2;
w_ef_rev=(1-w_lp_rev)/2;
D_plus_rev=sqrt(w_co2_rev*(Y_norm(:, 1)-0).^2+w_ef_rev*(Y_norm(:, 2)-0).^2+w_lp_rev*(Y_norm(:, 3)-0).^2);
D_minus_rev=sqrt(w_co2_rev*(Y_norm(:, 1)-1).^2+w_ef_rev*(Y_norm(:, 2)-1).^2+w_lp_rev*(Y_norm(:, 3)-1).^2);
df_global_pareto.TOPSIS_Score_Revised=D_minus_rev./(D_plus_rev+D_minus_rev);

% Sort Pareto front after appending all scores (both score columns retained)
df_global_ranked_equal=sortrows(df_global_pareto, 'TOPSIS_Score_Equal', 'descend');
df_global_ranked=df_global_ranked_equal;


% Standalone TOPSIS Selection (TS-EMO) - Equal Weights
Y_tsemo_objs=df_tsemo_pareto{:, target_cols_Y};
Y_tsemo_norm=zeros(size(Y_tsemo_objs));
Y_tsemo_norm(:, 1)=(Y_tsemo_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_tsemo_norm(:, 2)=(Y_tsemo_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);
Y_tsemo_norm(:, 3)=(Y_tsemo_objs(:, 3)-LP_global_min)/(LP_global_max-LP_global_min);
D_plus_tsemo=sqrt(w_co2_eq*(Y_tsemo_norm(:, 1)-0).^2+w_ef_eq*(Y_tsemo_norm(:, 2)-0).^2+w_lp_eq*(Y_tsemo_norm(:, 3)-0).^2);
D_minus_tsemo=sqrt(w_co2_eq*(Y_tsemo_norm(:, 1)-1).^2+w_ef_eq*(Y_tsemo_norm(:, 2)-1).^2+w_lp_eq*(Y_tsemo_norm(:, 3)-1).^2);
tsemo_topsis_scores=D_minus_tsemo./(D_plus_tsemo+D_minus_tsemo);
[~, best_tsemo_idx]=max(tsemo_topsis_scores);
Y_tsemo_topsis_winner=Y_tsemo_objs(best_tsemo_idx, :);

% Standalone TOPSIS Selection (NSGA-II) - Equal Weights
Y_nsga2_objs=df_nsga2_pareto{:, target_cols_Y};
Y_nsga2_norm=zeros(size(Y_nsga2_objs));
Y_nsga2_norm(:, 1)=(Y_nsga2_objs(:, 1)-CO2_global_min)/(CO2_global_max-CO2_global_min);
Y_nsga2_norm(:, 2)=(Y_nsga2_objs(:, 2)-EF_global_min)/(EF_global_max-EF_global_min);
Y_nsga2_norm(:, 3)=(Y_nsga2_objs(:, 3)-LP_global_min)/(LP_global_max-LP_global_min);
D_plus_nsga2=sqrt(w_co2_eq*(Y_nsga2_norm(:, 1)-0).^2+w_ef_eq*(Y_nsga2_norm(:, 2)-0).^2+w_lp_eq*(Y_nsga2_norm(:, 3)-0).^2);
D_minus_nsga2=sqrt(w_co2_eq*(Y_nsga2_norm(:, 1)-1).^2+w_ef_eq*(Y_nsga2_norm(:, 2)-1).^2+w_lp_eq*(Y_nsga2_norm(:, 3)-1).^2);
nsga2_topsis_scores=D_minus_nsga2./(D_plus_nsga2+D_minus_nsga2);
[~, best_nsga2_idx]=max(nsga2_topsis_scores);
Y_nsga2_topsis_winner=Y_nsga2_objs(best_nsga2_idx, :);

% Export ranked table (contains both TOPSIS_Score_Equal and TOPSIS_Score_Revised columns)
writetable(df_global_ranked_equal, fullfile(results_dir, 'Comparative_Global_3D_Pareto_TOPSIS.xlsx'));

% --- Diversity & Uniformity Metrics (Schott, 1995; Deb et al., 2002) ---
% 1. Schott Spacing Metric (S) - Front Uniformity (Schott, 1995)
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

% 2. Deb Spread Metric (Delta) - Consecutive Diversity (Deb et al., 2002)
[~, sort_tsemo_idx]=sort(Y_tsemo_norm(:, 1));
Y_tsemo_sorted=Y_tsemo_norm(sort_tsemo_idx, :);
d_tsemo_consec=sqrt(sum(diff(Y_tsemo_sorted).^2, 2));
d_mean_tsemo=mean(d_tsemo_consec);
delta_tsemo=sum(abs(d_tsemo_consec-d_mean_tsemo))/(length(d_tsemo_consec)*d_mean_tsemo);

[~, sort_nsga2_idx]=sort(Y_nsga2_norm(:, 1));
Y_nsga2_sorted=Y_nsga2_norm(sort_nsga2_idx, :);
d_nsga2_consec=sqrt(sum(diff(Y_nsga2_sorted).^2, 2));
d_mean_nsga2=mean(d_nsga2_consec);
delta_nsga2=sum(abs(d_nsga2_consec-d_mean_nsga2))/(length(d_nsga2_consec)*d_mean_nsga2);

% Hypervolume Trajectory Calculation
CO2_utopia=CO2_global_min;
CO2_nadir=CO2_global_max;
EF_utopia=EF_global_min;
EF_nadir=EF_global_max;
LP_utopia=LP_global_min;
LP_nadir=LP_global_max;
hv_ref=[1.05, 1.05, 1.05];

% TS-EMO Dynamic Hypervolume
total_rows_tsemo=size(df_tsemo, 1);
evals_tsemo_vector=50:3:total_rows_tsemo;
hv_tsemo=zeros(1, length(evals_tsemo_vector));
Y_tsemo_all=df_tsemo{:, target_cols_Y};
for c=1:length(evals_tsemo_vector)
    idx=evals_tsemo_vector(c);
    Y_snap=Y_tsemo_all(1:idx, :);
    v_idx=~isnan(Y_snap(:, 1)) & ~isnan(Y_snap(:, 2)) & ~isnan(Y_snap(:, 3)) & Y_snap(:, 1)<1e5;
    Y_snap_v=Y_snap(v_idx, :);
    f_idx=paretofront(Y_snap_v);
    Y_p=Y_snap_v(f_idx, :);
    
    Y_scaled=zeros(size(Y_p));
    Y_scaled(:, 1)=(Y_p(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
    Y_scaled(:, 2)=(Y_p(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
    Y_scaled(:, 3)=(Y_p(:, 3)-LP_utopia)/(LP_nadir-LP_utopia);
    
    abs_hv=hypervolume_3D_local(Y_scaled, hv_ref);
    hv_tsemo(c)=(abs_hv/prod(hv_ref))*100;
end

% NSGA-II Dynamic Hypervolume
total_rows_nsga2=size(df_nsga2, 1);
pop_size=50;
total_gens_nsga2=floor(total_rows_nsga2/pop_size);
evals_nsga2_vector=round(linspace(pop_size, total_rows_nsga2, total_gens_nsga2));
hv_nsga2=zeros(1, total_gens_nsga2);
Y_nsga2_all=df_nsga2{:, target_cols_Y};
for g=1:length(evals_nsga2_vector)
    idx=round(evals_nsga2_vector(g));
    Y_snap=Y_nsga2_all(1:idx, :);
    v_idx=~isnan(Y_snap(:, 1)) & ~isnan(Y_snap(:, 2)) & ~isnan(Y_snap(:, 3)) & Y_snap(:, 1)<1e5;
    Y_snap_v=Y_snap(v_idx, :);
    f_idx=paretofront(Y_snap_v);
    Y_p=Y_snap_v(f_idx, :);
    
    Y_scaled=zeros(size(Y_p));
    Y_scaled(:, 1)=(Y_p(:, 1)-CO2_utopia)/(CO2_nadir-CO2_utopia);
    Y_scaled(:, 2)=(Y_p(:, 2)-EF_utopia)/(EF_nadir-EF_utopia);
    Y_scaled(:, 3)=(Y_p(:, 3)-LP_utopia)/(LP_nadir-LP_utopia);
    
    abs_hv=hypervolume_3D_local(Y_scaled, hv_ref);
    hv_nsga2(g)=(abs_hv/prod(hv_ref))*100;
end


%% --- 5. Computational Time & Kernel Overhead Decomposition ---

% Extract Exec_Time columns
exec_col_tsemo=find(contains(df_tsemo.Properties.VariableNames, 'Exec_Time'), 1);
raw_exec_tsemo=df_tsemo{:, exec_col_tsemo};
exec_col_nsga2=find(contains(df_nsga2.Properties.VariableNames, 'Exec_Time'), 1);
raw_exec_nsga2=df_nsga2{:, exec_col_nsga2};

% Discard initial 50 seed points for TS-EMO iterations
n_seed=50;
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

% Parse true NSGA-II generation wall-clock timestamps from log
if isfile(nsga2_log_file)
    raw_nsga2_text=fileread(nsga2_log_file);
    start_token=regexp(raw_nsga2_text, '\[(\d{2}-[A-Za-z]{3}-\d{4}\s+\d{2}:\d{2}:\d{2})\]\s+<strong>Logging started', 'tokens');
    gen_tokens=regexp(raw_nsga2_text, '\[(\d{2}-[A-Za-z]{3}-\d{4}\s+\d{2}:\d{2}:\d{2})\]\s+<strong>NSGA-II GENERATION\s+(\d+)', 'tokens');
    
    if ~isempty(start_token) && ~isempty(gen_tokens)
        t_start_nsga2=datetime(start_token{1}{1}, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss');
        n_gens_logged=length(gen_tokens);
        nsga2_cum_hours=zeros(n_gens_logged, 1);
        
        for g=1:n_gens_logged
            t_gen_g=datetime(gen_tokens{g}{1}, 'InputFormat', 'dd-MMM-yyyy HH:mm:ss');
            nsga2_cum_hours(g)=hours(t_gen_g-t_start_nsga2);
        end
        nsga2_evals_timing_vec=(1:n_gens_logged)'*pop_size;
    end
else
    n_nsga2_batches=floor(length(raw_exec_nsga2)/batch_size);
    nsga2_batch_matrix=reshape(raw_exec_nsga2(1:n_nsga2_batches*batch_size), batch_size, n_nsga2_batches);
    nsga2_batch_wall=max(nsga2_batch_matrix, [], 1)';
    nsga2_evals_timing_vec=(1:n_nsga2_batches)*batch_size;
    nsga2_cum_hours=cumsum(nsga2_batch_wall)/60;
end
total_nsga2_sim_cpu_min=sum(raw_exec_nsga2);

% Hypervolume Milestone Tracker (Standard Milestones + Exact TS-EMO Plateau Target)
hv_thresholds=[83, 85, 88, 90, 92, 93, max(hv_tsemo)];
milestone_summary=cell(length(hv_thresholds), 7);

for t=1:length(hv_thresholds)
    th=hv_thresholds(t);
    
    % Format milestone label cleanly
    if t==length(hv_thresholds)
        m_label=sprintf('Target: TS-EMO Max (%.2f%%)', th);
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


%% --- 6. Admissible Subset Analysis (Admissibility Filter) ---
% Baseline (un-tuned DMC: q1=10, r_i=0.1) performance over the same 24h scenario
baseline_excel='baseline.xlsx';
df_baseline=readtable(baseline_excel, 'PreserveVariableNames', true);
BASE_CO2=df_baseline.('CO2 [g]');
BASE_EF=df_baseline.('E-factor [kg_waste/mg_product]');
BASE_LP=df_baseline.(lp_col_name);

% Filtering based on Admissibility Status
admissible_mask=(df_global_pareto.('Admissibility Status')==1);
df_admissible=df_global_pareto(admissible_mask, :);
Y_admissible_objs=df_admissible{:, target_cols_Y};

% Algorithm breakdown within the admissible subset
count_tsemo_admissible=sum(strcmp(df_admissible.Algorithm, 'TS-EMO'));
count_nsga2_admissible=sum(strcmp(df_admissible.Algorithm, 'NSGA-II'));
count_hist_admissible=sum(strcmp(df_admissible.Algorithm, 'Historical Dataset'));

% Pareto dominance check against baseline across all 3 SSbD objectives
dom_baseline_mask=(Y_admissible_objs(:, 1)<=BASE_CO2 & Y_admissible_objs(:, 2)<=BASE_EF & Y_admissible_objs(:, 3)<=BASE_LP) & ...
    (Y_admissible_objs(:, 1)<BASE_CO2 | Y_admissible_objs(:, 2)<BASE_EF | Y_admissible_objs(:, 3)<BASE_LP);

% Add dominance flag directly to the admissible table
df_admissible.('Dominates Baseline')=double(dom_baseline_mask);

num_dom_baseline=sum(dom_baseline_mask);
df_dom_baseline=df_admissible(dom_baseline_mask, :);
count_tsemo_dom_base=sum(strcmp(df_dom_baseline.Algorithm, 'TS-EMO'));
count_nsga2_dom_base=sum(strcmp(df_dom_baseline.Algorithm, 'NSGA-II'));
count_hist_dom_base=sum(strcmp(df_dom_baseline.Algorithm, 'Historical Dataset'));

df_admissible_ranked_equal=sortrows(df_admissible, 'TOPSIS_Score_Equal', 'descend');
df_admissible_ranked_revised=sortrows(df_admissible, 'TOPSIS_Score_Revised', 'descend');
writetable(df_admissible_ranked_revised, fullfile(results_dir, 'Comparative_Admissible_3D_TOPSIS.xlsx'));



%% --- 7. Terminal Performance Report ---
fprintf('\n%s\n', repmat('=', 1, 88));
fprintf('        UNIFIED ALGORITHM COMPARISON REPORT: NSGA-II (GA) vs TS-EMO (BO) 3D              \n');
fprintf('%s\n', repmat('=', 1, 88));
fprintf('Standalone NSGA-II 3D Pareto Points : %d\n', num_nsga2_pareto);
fprintf('Standalone TS-EMO 3D Pareto Points  : %d\n', num_tsemo_pareto);
fprintf('%s\n', repmat('-', 1, 88));
fprintf('NSGA-II points dominated by TS-EMO  : %d (%.2f%%)\n', nsga2_dom_by_tsemo, (nsga2_dom_by_tsemo/num_nsga2_pareto)*100);
fprintf('TS-EMO points dominated by NSGA-II  : %d (%.2f%%)\n', tsemo_dom_by_nsga2, (tsemo_dom_by_nsga2/num_tsemo_pareto)*100);
fprintf('%s\n', repmat('=', 1, 88));
fprintf('GLOBAL CONSOLIDATED PARETO FRONT BREAKDOWN (Total: %d points)\n', size(df_global_pareto, 1));
fprintf('  • NSGA-II Contributions           : %d (%.2f%%)\n', count_nsga2_global, (count_nsga2_global/size(df_global_pareto, 1))*100);
fprintf('  • TS-EMO Contributions            : %d (%.2f%%)\n', count_tsemo_global, (count_tsemo_global/size(df_global_pareto, 1))*100);
fprintf('  • Historical Dataset              : %d (%.2f%%)\n', count_hist_global, (count_hist_global/size(df_global_pareto, 1))*100);
fprintf('%s\n', repmat('=', 1, 88));
fprintf('HYPERVOLUME CONVERGENCE & COMPUTATIONAL SPEED-UP MILESTONES:\n\n');
disp(df_milestones);
fprintf('%s\n', repmat('-', 1, 88));
fprintf('FRONT DIVERSITY & COVERAGE METRICS:\n');
fprintf('  • NSGA-II Spacing (Schott S)      : %.4f\n', spacing_nsga2);
fprintf('  • TS-EMO Spacing (Schott S)       : %.4f\n', spacing_tsemo);
fprintf('  • NSGA-II Spread (Deb Delta)      : %.4f\n', delta_nsga2);
fprintf('  • TS-EMO Spread (Deb Delta)       : %.4f\n', delta_tsemo);
fprintf('  • Final NSGA-II Hypervolume       : %.2f%%\n', max(hv_nsga2));
fprintf('  • Final TS-EMO Hypervolume        : %.2f%%\n', max(hv_tsemo));
fprintf('%s\n', repmat('=', 1, 88));
fprintf('COMPUTATIONAL TIME DECOMPOSITION & OVERHEAD:\n');
fprintf('  • NSGA-II Total Wall-Clock Time   : %6.2f hours (%d evals)\n', nsga2_cum_hours(end), nsga2_evals_timing_vec(end));
fprintf('    - Cumulative CPU Sim Effort     : %6.2f hours (All workers summed)\n', total_nsga2_sim_cpu_min/60);
fprintf('  • TS-EMO Total Wall-Clock Time    : %6.2f hours (%d evals)\n', total_algo_time_min/60, tsemo_evals_timing_vec(end));
fprintf('    - Pure Simulation Wall Time     : %6.2f hours (%5.2f%%)\n', total_sim_wall_min/60, overall_pct_sim);
fprintf('    - GP Kernel & BO Overhead       : %6.2f hours (%5.2f%% | Min: %.2f min, Mean: %.2f min, Max: %.2f min per batch)\n', total_kernel_time_min/60, overall_pct_kernel, min(t_kernel_overhead), mean(t_kernel_overhead), max(t_kernel_overhead));
fprintf('    - Cumulative CPU Sim Effort     : %6.2f hours (All workers summed)\n', total_sim_cpu_min/60);
fprintf('  • Overall Wall-Clock Speed-up     : %.2fx\n', nsga2_cum_hours(end)/tsemo_cum_hours(end));
fprintf('%s\n', repmat('=', 1, 88));
fprintf('TOP 5 OPTIMAL COMPROMISE TUNINGS - EQUAL WEIGHTS (1/3, 1/3, 1/3):\n\n');
disp(df_global_ranked_equal(1:min(5, size(df_global_ranked_equal, 1)), [target_cols_all, {'Algorithm', 'TOPSIS_Score_Equal'}]));
fprintf('%s\n', repmat('-', 1, 88));

fprintf('%s\n', repmat('=', 1, 88));
fprintf('ADMISSIBLE SUBSET ANALYSIS (Admissibility Filter: %d / %d points)\n', size(df_admissible, 1), size(df_global_pareto, 1));
fprintf('Breakdown of Admissible Candidates (Total: %d points):\n', size(df_admissible, 1));
fprintf('  • TS-EMO Contributions            : %d (%.2f%%)\n', count_tsemo_admissible, (count_tsemo_admissible/size(df_admissible, 1))*100);
fprintf('  • NSGA-II Contributions           : %d (%.2f%%)\n', count_nsga2_admissible, (count_nsga2_admissible/size(df_admissible, 1))*100);
fprintf('  • Historical Dataset              : %d (%.2f%%)\n', count_hist_admissible, (count_hist_admissible/size(df_admissible, 1))*100);
fprintf('%s\n', repmat('-', 1, 88));
fprintf('%s\n', repmat('-', 1, 88));
fprintf('Admissible configurations strictly dominating Baseline: %d / %d (%.2f%%)\n', ...
    num_dom_baseline, size(df_admissible, 1), (num_dom_baseline/size(df_admissible, 1))*100);
fprintf('  • TS-EMO Contributions            : %d (%.2f%%)\n', count_tsemo_dom_base, (count_tsemo_dom_base/num_dom_baseline)*100);
fprintf('  • NSGA-II Contributions           : %d (%.2f%%)\n', count_nsga2_dom_base, (count_nsga2_dom_base/num_dom_baseline)*100);
fprintf('  • Historical Dataset              : %d (%.2f%%)\n', count_hist_dom_base, (count_hist_dom_base/num_dom_baseline)*100);
fprintf('%s\n', repmat('-', 1, 88));

fprintf('TOP 5 ADMISSIBLE TUNINGS - EQUAL WEIGHTS (1/3, 1/3, 1/3):\n\n');
disp(df_admissible_ranked_equal(1:min(5, size(df_admissible_ranked_equal, 1)), [target_cols_all, {'Algorithm', 'TOPSIS_Score_Equal'}]));

fprintf('%s\n', repmat('-', 1, 88));
fprintf('TOP 5 ADMISSIBLE TUNINGS - REVISED WEIGHTS (w1=%.3f, w2=%.3f, w3=%.2f):\n\n', w_co2_rev, w_ef_rev, w_lp_rev);
disp(df_admissible_ranked_revised(1:min(5, size(df_admissible_ranked_revised, 1)), [target_cols_all, {'Algorithm', 'TOPSIS_Score_Revised'}]));


% Export tables to results directory
writetable(df_milestones, fullfile(results_dir, 'Comparative_3D_Milestones_Speed_up.xlsx'));
writetable(df_tsemo_breakdown, fullfile(results_dir, 'TSEMO_3D_Detailed_Kernel_Time_Breakdown.xlsx'));


%% --- 8. Publication-Ready Visualizations ---
j_color=[0.15, 0.15, 0.15];

% --- PLOT 1: Comparative 3D Hypervolume Convergence Profile ---
fig1=figure('Name', '3D Hypervolume Convergence', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 15, 16.5, 11.5]);
ax1=axes('Parent', fig1);
hold(ax1, 'on'); box(ax1, 'on'); grid(ax1, 'on');
set(ax1, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax1, evals_nsga2_vector, hv_nsga2, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II (Genetic Algorithm)');
plot(ax1, evals_tsemo_vector, hv_tsemo, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2, 'MarkerSize', 5, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO (Bayesian Optimization)');
xline(ax1, evals_tsemo_vector(end), '--', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 1.2, 'DisplayName', 'TS-EMO Plateau Stop');
xlabel(ax1, 'Total Function Evaluations', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax1, 'Hypervolume Coverage (%)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax1, '3D Sample Efficiency & Convergence Speed', 'FontWeight', 'bold', 'Color', j_color);
all_hv=[hv_tsemo, hv_nsga2];
min_hv=min(all_hv);
max_hv=max(all_hv);
hv_span=max_hv-min_hv;
y_min=max(0, min_hv-0.10*hv_span);
y_max=min(100, max_hv+0.10*hv_span);
ylim(ax1, [y_min, y_max]);
lgd1=legend(ax1, 'Location', 'southeast');
set(lgd1, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


% --- PLOT 2: Direct 3D Pareto Front Comparison ---
fig2=figure('Name', '3D Pareto Front Comparison', 'Color', 'w', 'Units', 'centimeters', 'Position', [17.5, 15, 16.5, 11.5]);
ax2=axes('Parent', fig2);
hold(ax2, 'on'); box(ax2, 'on'); grid(ax2, 'on');
set(ax2, 'Color', 'w', 'BoxStyle', 'full', 'FontSize', 9.5, 'FontName', 'Arial', 'LineWidth', 1.0, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'ZColor', j_color, 'ZScale', 'log', 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
zlim(ax2, [5, 4000]);
set(ax2, 'ZTick', [10, 100, 1000, 4000]);
scatter3(ax2, Y_hist(:, 1), Y_hist(:, 2), Y_hist(:, 3), 10, [0.85, 0.85, 0.85], 'filled', 'MarkerFaceAlpha', 0.3, 'DisplayName', 'Historical Dataset');
scatter3(ax2, Y_nsga2_pareto(:, 1), Y_nsga2_pareto(:, 2), Y_nsga2_pareto(:, 3), 28, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'NSGA-II Pareto Front');
scatter3(ax2, Y_tsemo_pareto(:, 1), Y_tsemo_pareto(:, 2), Y_tsemo_pareto(:, 3), 28, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'TS-EMO Pareto Front');
scatter3(ax2, Y_nsga2_topsis_winner(1), Y_nsga2_topsis_winner(2), Y_nsga2_topsis_winner(3), 90, 'p', 'MarkerFaceColor', [0.8, 0.2, 0.2], 'MarkerEdgeColor', 'k', 'LineWidth', 1.0, 'DisplayName', 'NSGA-II TOPSIS Winner');
scatter3(ax2, Y_tsemo_topsis_winner(1), Y_tsemo_topsis_winner(2), Y_tsemo_topsis_winner(3), 90, 'p', 'MarkerFaceColor', [0.1, 0.4, 0.8], 'MarkerEdgeColor', 'k', 'LineWidth', 1.0, 'DisplayName', 'TS-EMO TOPSIS Winner');
view(ax2, 3);
xlabel(ax2, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
ylabel(ax2, {'E-factor', '[kg_{waste}/mg_{product}]'}, 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
zlabel(ax2, ['Lost Product [', char(181), 'g] (log scale)'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', 'k');
%title(ax2, '3D Pareto Front Comparison: NSGA-II vs TS-EMO', 'FontWeight', 'bold', 'Color', j_color);
lgd2=legend(ax2, 'Location', 'best');
set(lgd2, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');
lgd2.Units='normalized';
lgd2.Position=[0.65, 0.33, 0.25, 0.18];


% --- PLOT 3: Global Consolidated 3D Front & TOPSIS Champion Selection ---
fig3=figure('Name', '3D Global Consolidated Pareto Front & TOPSIS Winner', 'Color', 'w', 'Units', 'centimeters', 'Position', [34, 15, 16.5, 11.5]);
ax3=axes('Parent', fig3);
hold(ax3, 'on');
box(ax3, 'on');
grid(ax3, 'on');

% Full bounding box styling preserving natural Utopia point origin (0, 16, 5)
set(ax3, 'BoxStyle', 'full', 'Color', 'w', 'XColor', j_color, 'YColor', j_color, 'ZColor', j_color, 'FontSize', 9.5, 'FontName', 'Arial', 'LineWidth', 1.0, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.4, 'TickDir', 'in', 'ZScale', 'log');
set(ax3, 'YDir', 'normal');
xlim(ax3, [-5, 100]);
xticks(ax3, 0:20:100);
ylim(ax3, [16, 20]);
zlim(ax3, [5, 4000]);
set(ax3, 'ZTick', [10, 100, 1000, 4000]);
%pbaspect(ax3, [1.1, 1.0, 0.85]);
%pbaspect(ax3, [1.45, 1.0, 0.75]);

Y_global_ranked_objs=df_global_ranked{:, target_cols_Y};
Y_topsis_winner=Y_global_ranked_objs(1, :);
tsemo_cons_mask=strcmp(df_global_ranked.Algorithm, 'TS-EMO');
nsga2_cons_mask=strcmp(df_global_ranked.Algorithm, 'NSGA-II');
hist_cons_mask=strcmp(df_global_ranked.Algorithm, 'Historical Dataset');
Y_tsemo_cons=Y_global_ranked_objs(tsemo_cons_mask, :);
Y_nsga2_cons=Y_global_ranked_objs(nsga2_cons_mask, :);
Y_hist_cons=Y_global_ranked_objs(hist_cons_mask, :);

% Ultra-pale ghost projection palettes
c_nsga2_proj=[0.95, 0.78, 0.78];
c_tsemo_proj=[0.75, 0.86, 0.96];
c_top_proj=[0.96, 0.90, 0.65];

% 1. Floor projections (z = 5 plane: CO2 vs E-factor)
scatter3(ax3, Y_nsga2_cons(:, 1), Y_nsga2_cons(:, 2), repmat(5, size(Y_nsga2_cons, 1), 1), 10, c_nsga2_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, Y_tsemo_cons(:, 1), Y_tsemo_cons(:, 2), repmat(5, size(Y_tsemo_cons, 1), 1), 10, c_tsemo_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, Y_topsis_winner(1), Y_topsis_winner(2), 5, 65, 'p', 'MarkerFaceColor', c_top_proj, 'MarkerEdgeColor', [0.75, 0.70, 0.50], 'LineWidth', 0.7, 'MarkerFaceAlpha', 0.40, 'HandleVisibility', 'off');

% 2. Back wall projections (y = 20 plane: CO2 vs Lost Product knee)
scatter3(ax3, Y_nsga2_cons(:, 1), repmat(20, size(Y_nsga2_cons, 1), 1), Y_nsga2_cons(:, 3), 10, c_nsga2_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, Y_tsemo_cons(:, 1), repmat(20, size(Y_tsemo_cons, 1), 1), Y_tsemo_cons(:, 3), 10, c_tsemo_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, Y_topsis_winner(1), 20, Y_topsis_winner(3), 65, 'p', 'MarkerFaceColor', c_top_proj, 'MarkerEdgeColor', [0.75, 0.70, 0.50], 'LineWidth', 0.7, 'MarkerFaceAlpha', 0.40, 'HandleVisibility', 'off');

% 3. Side wall projections (x = 100 plane: E-factor vs Lost Product)
scatter3(ax3, repmat(100, size(Y_nsga2_cons, 1), 1), Y_nsga2_cons(:, 2), Y_nsga2_cons(:, 3), 10, c_nsga2_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, repmat(100, size(Y_tsemo_cons, 1), 1), Y_tsemo_cons(:, 2), Y_tsemo_cons(:, 3), 10, c_tsemo_proj, 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.30, 'HandleVisibility', 'off');
scatter3(ax3, 100, Y_topsis_winner(2), Y_topsis_winner(3), 65, 'p', 'MarkerFaceColor', c_top_proj, 'MarkerEdgeColor', [0.75, 0.70, 0.50], 'LineWidth', 0.7, 'MarkerFaceAlpha', 0.40, 'HandleVisibility', 'off');

% 4. Primary 3D Pareto front candidates
if ~isempty(Y_hist_cons)
    scatter3(ax3, Y_hist_cons(:, 1), Y_hist_cons(:, 2), Y_hist_cons(:, 3), 25, [0.5, 0.5, 0.5], 'filled', 'DisplayName', 'Historical (Pareto)');
end
scatter3(ax3, Y_nsga2_cons(:, 1), Y_nsga2_cons(:, 2), Y_nsga2_cons(:, 3), 30, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'NSGA-II (Pareto)');
scatter3(ax3, Y_tsemo_cons(:, 1), Y_tsemo_cons(:, 2), Y_tsemo_cons(:, 3), 30, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'TS-EMO (Pareto)');
h_top3=scatter3(ax3, Y_topsis_winner(1), Y_topsis_winner(2), Y_topsis_winner(3), 110, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1, 'DisplayName', 'TOPSIS Winner');
uistack(h_top3, 'top');

view(ax3, 3);
xlabel(ax3, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
ylabel(ax3, {'E-factor', '[kg_{waste}/mg_{product}]'}, 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
zlabel(ax3, ['Lost Product [', char(181), 'g] (log scale)'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', 'k');

lgd3=legend(ax3);
set(lgd3, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');
lgd3.Units='normalized';
lgd3.Position=[0.75, 0.32, 0.25, 0.18];


% --- PLOT 4: 2D Pairwise Projections Dashboard ---
fig4=figure('Name', '3D Global Consolidated 2D Projections', 'Color', 'w', 'Position', [100, 100, 1150, 420]);
co2_min=min(Y_global_ranked_objs(:, 1));
co2_max=max(Y_global_ranked_objs(:, 1));
co2_pad=0.05*(co2_max-co2_min);
ef_min=min(Y_global_ranked_objs(:, 2));
ef_max=max(Y_global_ranked_objs(:, 2));
ef_pad=0.05*(ef_max-ef_min);
lp_min=min(Y_global_ranked_objs(:, 3));
lp_max=max(Y_global_ranked_objs(:, 3));

% Subplot 1: CO2 Emissions vs E-factor
ax_p1=axes('Position', [0.07, 0.15, 0.25, 0.68]);
hold(ax_p1, 'on'); box(ax_p1, 'on'); grid(ax_p1, 'on');
set(ax_p1, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_hist_cons)
    p_hs=scatter(ax_p1, Y_hist_cons(:, 1), Y_hist_cons(:, 2), 25, [0.5, 0.5, 0.5], 'filled', 'DisplayName', 'Historical (Pareto)');
end
p_ns=scatter(ax_p1, Y_nsga2_cons(:, 1), Y_nsga2_cons(:, 2), 30, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'NSGA-II (Pareto)');
p_ts=scatter(ax_p1, Y_tsemo_cons(:, 1), Y_tsemo_cons(:, 2), 30, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'TS-EMO (Pareto)');
p_top=scatter(ax_p1, Y_topsis_winner(1), Y_topsis_winner(2), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.3, 'DisplayName', 'TOPSIS Winner');
xlabel(ax_p1, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_p1, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
%title(ax_p1, 'Environment vs Sustainability', 'FontWeight', 'bold', 'Color', j_color);
xlim(ax_p1, [co2_min-co2_pad, co2_max+co2_pad]);
ylim(ax_p1, [ef_min-ef_pad, ef_max+ef_pad]);

% Subplot 2: CO2 Emissions vs Lost Product
ax_p2=axes('Position', [0.38, 0.15, 0.25, 0.68]);
hold(ax_p2, 'on'); box(ax_p2, 'on'); grid(ax_p2, 'on');
set(ax_p2, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'YScale', 'log', 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_hist_cons)
    scatter(ax_p2, Y_hist_cons(:, 1), Y_hist_cons(:, 3), 25, [0.5, 0.5, 0.5], 'filled');
end
scatter(ax_p2, Y_nsga2_cons(:, 1), Y_nsga2_cons(:, 3), 30, [0.8, 0.2, 0.2], 'filled');
scatter(ax_p2, Y_tsemo_cons(:, 1), Y_tsemo_cons(:, 3), 30, [0.1, 0.4, 0.8], 'filled');
scatter(ax_p2, Y_topsis_winner(1), Y_topsis_winner(3), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
xlabel(ax_p2, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_p2, ['Lost Product [', char(181), 'g] (log scale)'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', j_color);
%title(ax_p2, 'Environment vs Quality Loss', 'FontWeight', 'bold', 'Color', j_color);
xlim(ax_p2, [co2_min-co2_pad, co2_max+co2_pad]);
ylim(ax_p2, [5, 4000]);
set(ax_p2, 'YTick', [10, 100, 1000, 4000]);

% Subplot 3: E-factor vs Lost Product
ax_p3=axes('Position', [0.69, 0.15, 0.25, 0.68]);
hold(ax_p3, 'on'); box(ax_p3, 'on'); grid(ax_p3, 'on');
set(ax_p3, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'YScale', 'log', 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_hist_cons)
    scatter(ax_p3, Y_hist_cons(:, 2), Y_hist_cons(:, 3), 25, [0.5, 0.5, 0.5], 'filled');
end
scatter(ax_p3, Y_nsga2_cons(:, 2), Y_nsga2_cons(:, 3), 30, [0.8, 0.2, 0.2], 'filled');
scatter(ax_p3, Y_tsemo_cons(:, 2), Y_tsemo_cons(:, 3), 30, [0.1, 0.4, 0.8], 'filled');
scatter(ax_p3, Y_topsis_winner(2), Y_topsis_winner(3), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.3);
xlabel(ax_p3, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_p3, ['Lost Product [', char(181), 'g] (log scale)'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', j_color);
%title(ax_p3, 'Sustainability vs Quality Loss', 'FontWeight', 'bold', 'Color', j_color);
xlim(ax_p3, [ef_min-ef_pad, ef_max+ef_pad]);
ylim(ax_p3, [5, 4000]);
set(ax_p3, 'YTick', [10, 100, 1000, 4000]);

if ~isempty(Y_hist_cons)
    lgd4=legend([p_hs, p_ns, p_ts, p_top], ...
        {'Historical (Pareto)', 'NSGA-II (Pareto)', 'TS-EMO (Pareto)', 'TOPSIS Winner'}, ...
        'Orientation', 'horizontal');
else
    lgd4=legend([p_ns, p_ts, p_top], ...
        {'NSGA-II (Pareto)', 'TS-EMO (Pareto)', 'TOPSIS Winner'}, ...
        'Orientation', 'horizontal');
end
set(lgd4, 'Position', [0.34, 0.88, 0.30, 0.055], 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


% --- PLOT 5: Direct Wall-Clock Time Comparison (NSGA-II vs TS-EMO) ---
fig5=figure('Name', '3D Wall-Clock Time Comparison', 'Color', 'w', 'Units', 'centimeters', 'Position', [17.5, 1.5, 16.5, 11.5]);
ax5=axes('Parent', fig5);
hold(ax5, 'on'); box(ax5, 'on'); grid(ax5, 'on');
set(ax5, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax5, nsga2_evals_timing_vec, nsga2_cum_hours, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 2.0, 'MarkerSize', 4, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'NSGA-II (GA)');
plot(ax5, tsemo_evals_timing_vec, tsemo_cum_hours, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 2.0, 'MarkerSize', 4, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'TS-EMO (BO)');
xlabel(ax5, 'Total Function Evaluations', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax5, 'Cumulative Wall-Clock Time (h)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax5, '3D Computational Time Scaling vs Evaluations', 'FontWeight', 'bold', 'Color', j_color);
lgd5=legend(ax5, 'Location', 'northwest');
set(lgd5, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


% --- PLOT 6: TS-EMO Computational Effort Decomposition ---
fig6=figure('Name', '3D TS-EMO Cumulative Time Breakdown', 'Color', 'w', 'Units', 'centimeters', 'Position', [34, 1.5, 16.5, 11.5]);
ax6=axes('Parent', fig6);
hold(ax6, 'on'); box(ax6, 'on'); grid(ax6, 'on');
set(ax6, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
plot(ax6, iter_indices, cumsum(t_total_iter)/60, '-k', 'LineWidth', 2.2, 'DisplayName', 'Total Algorithm Time');
plot(ax6, iter_indices, cumsum(t_sim_wall)/60, '-o', 'Color', [0.1, 0.4, 0.8], 'LineWidth', 1.8, 'MarkerSize', 4, 'MarkerFaceColor', [0.1, 0.4, 0.8], 'DisplayName', 'Simulation Time');
plot(ax6, iter_indices, cumsum(t_kernel_overhead)/60, '-s', 'Color', [0.8, 0.2, 0.2], 'LineWidth', 1.8, 'MarkerSize', 4, 'MarkerFaceColor', [0.8, 0.2, 0.2], 'DisplayName', 'GP Kernel Overhead');
xlabel(ax6, 'TS-EMO Iteration', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax6, 'Cumulative Wall-Clock Time (h)', 'FontWeight', 'bold', 'Color', j_color);
%title(ax6, 'TS-EMO 3D Computational Effort Decomposition', 'FontWeight', 'bold', 'Color', j_color);
lgd6=legend(ax6, 'Location', 'northwest');
set(lgd6, 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


% --- PLOT 7: 3D Admissible Pareto Front & Optimized DMC x* ---
fig7=figure('Name', '3D Admissible Pareto Front', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 1, 16.5, 11.5]);
ax7=axes('Parent', fig7);
hold(ax7, 'on');
box(ax7, 'on');
grid(ax7, 'on');

% Visual styling matching Plot 3 with linear z-axis
set(ax7, 'BoxStyle', 'full', 'Color', 'w', 'XColor', j_color, 'YColor', j_color, 'ZColor', j_color, 'FontSize', 9.5, 'FontName', 'Arial', 'LineWidth', 1.0, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.4, 'TickDir', 'in');
zlim(ax7, [0, 200]);
set(ax7, 'ZTick', 0:50:200);

% Extract admissible subsets and targets
Y_adm_sorted=df_admissible_ranked_revised{:, target_cols_Y};
Y_winner_xstar=Y_adm_sorted(1, :);
Y_baseline=[BASE_CO2, BASE_EF, BASE_LP];
adm_tsemo_mask=strcmp(df_admissible_ranked_revised.Algorithm, 'TS-EMO');
adm_nsga2_mask=strcmp(df_admissible_ranked_revised.Algorithm, 'NSGA-II');
adm_hist_mask=strcmp(df_admissible_ranked_revised.Algorithm, 'Historical Dataset');
Y_adm_tsemo=Y_adm_sorted(adm_tsemo_mask, :);
Y_adm_nsga2=Y_adm_sorted(adm_nsga2_mask, :);
Y_adm_hist=Y_adm_sorted(adm_hist_mask, :);

% Ground reference drop lines and floor pads at z=0
z_base_dense=linspace(0, Y_baseline(3), 30);
z_star_dense=linspace(0, Y_winner_xstar(3), 20);

plot3(ax7, repmat(Y_baseline(1), 1, 30), repmat(Y_baseline(2), 1, 30), z_base_dense, ':', 'Color', [0.35, 0.70, 0.70], 'LineWidth', 1.4, 'HandleVisibility', 'off');
scatter3(ax7, Y_baseline(1), Y_baseline(2), 0, 24, [0.45, 0.80, 0.80], 'filled', 'MarkerEdgeColor', [0.25, 0.60, 0.60], 'LineWidth', 0.5, 'MarkerFaceAlpha', 0.35, 'HandleVisibility', 'off');

plot3(ax7, repmat(Y_winner_xstar(1), 1, 20), repmat(Y_winner_xstar(2), 1, 20), z_star_dense, ':', 'Color', [0.85, 0.70, 0.30], 'LineWidth', 1.4, 'HandleVisibility', 'off');
scatter3(ax7, Y_winner_xstar(1), Y_winner_xstar(2), 0, 24, [0.95, 0.82, 0.35], 'filled', 'MarkerEdgeColor', [0.75, 0.55, 0.20], 'LineWidth', 0.5, 'MarkerFaceAlpha', 0.40, 'HandleVisibility', 'off');

% Scatter candidate subsets
if ~isempty(Y_adm_hist)
    scatter3(ax7, Y_adm_hist(:, 1), Y_adm_hist(:, 2), Y_adm_hist(:, 3), 25, [0.5, 0.5, 0.5], 'filled', 'DisplayName', 'Historical (Admissible)');
end
scatter3(ax7, Y_adm_nsga2(:, 1), Y_adm_nsga2(:, 2), Y_adm_nsga2(:, 3), 30, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'NSGA-II (Admissible)');
scatter3(ax7, Y_adm_tsemo(:, 1), Y_adm_tsemo(:, 2), Y_adm_tsemo(:, 3), 30, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'TS-EMO (Admissible)');

% Target benchmarks
scatter3(ax7, Y_baseline(1), Y_baseline(2), Y_baseline(3), 95, 'd', 'MarkerFaceColor', [0.1, 0.75, 0.75], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1, 'DisplayName', 'Default Baseline DMC');
h_star=scatter3(ax7, Y_winner_xstar(1), Y_winner_xstar(2), Y_winner_xstar(3), 130, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1, 'DisplayName', 'Optimized DMC x* (w_3=3/4)');
uistack(h_star, 'top');

view(ax7, 3);
xlabel(ax7, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
ylabel(ax7, {'E-factor', '[kg_{waste}/mg_{product}]'}, 'FontWeight', 'bold', 'FontSize', 10, 'Color', j_color);
zlabel(ax7, ['Lost Product [', char(181), 'g]'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', 'k');

lgd7=legend(ax7, 'Location', 'northeast');
set(lgd7, 'TextColor', j_color, 'Color', 'w', 'EdgeColor', [0.8, 0.8, 0.8], 'FontSize', 8.5);

% Custom positioning inside the upper-right corner of the plot axes
% [left, bottom, width, height] relative to the figure window
lgd7.Units='normalized';
lgd7.Position=[0.40, 0.65, 0.28, 0.22];


% --- PLOT 8: 2D Pairwise Projections of Admissible Subset ---
fig8=figure('Name', '3D Admissible 2D Projections', 'Color', 'w', 'Position', [100, 100, 1150, 420]);

% Subplot 1: CO2 vs E-factor
ax_a1=axes('Position', [0.07, 0.15, 0.25, 0.68]);
hold(ax_a1, 'on');
box(ax_a1, 'on');
grid(ax_a1, 'on');
set(ax_a1, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_adm_hist)
    p_ha=scatter(ax_a1, Y_adm_hist(:, 1), Y_adm_hist(:, 2), 25, [0.5, 0.5, 0.5], 'filled', 'DisplayName', 'Historical (Admissible)');
end
p_na=scatter(ax_a1, Y_adm_nsga2(:, 1), Y_adm_nsga2(:, 2), 30, [0.8, 0.2, 0.2], 'filled', 'DisplayName', 'NSGA-II (Admissible)');
p_ta=scatter(ax_a1, Y_adm_tsemo(:, 1), Y_adm_tsemo(:, 2), 30, [0.1, 0.4, 0.8], 'filled', 'DisplayName', 'TS-EMO (Admissible)');
p_ba=scatter(ax_a1, Y_baseline(1), Y_baseline(2), 95, 'd', 'MarkerFaceColor', [0.1, 0.75, 0.75], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1, 'DisplayName', 'Default Baseline DMC');
p_sa=scatter(ax_a1, Y_winner_xstar(1), Y_winner_xstar(2), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2, 'DisplayName', 'Optimized DMC x* (w_3=3/4)');
xlabel(ax_a1, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_a1, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
ylim(ax_a1, [18.5, 19.5]);
uistack(p_ba, 'top');
uistack(p_sa, 'top');

% Subplot 2: CO2 vs Lost Product (Linear 0-200)
ax_a2=axes('Position', [0.38, 0.15, 0.25, 0.68]);
hold(ax_a2, 'on');
box(ax_a2, 'on');
grid(ax_a2, 'on');
set(ax_a2, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_adm_hist)
    scatter(ax_a2, Y_adm_hist(:, 1), Y_adm_hist(:, 3), 25, [0.5, 0.5, 0.5], 'filled');
end
scatter(ax_a2, Y_adm_nsga2(:, 1), Y_adm_nsga2(:, 3), 30, [0.8, 0.2, 0.2], 'filled');
scatter(ax_a2, Y_adm_tsemo(:, 1), Y_adm_tsemo(:, 3), 30, [0.1, 0.4, 0.8], 'filled');
p_ba2=scatter(ax_a2, Y_baseline(1), Y_baseline(3), 95, 'd', 'MarkerFaceColor', [0.1, 0.75, 0.75], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1);
p_sa2=scatter(ax_a2, Y_winner_xstar(1), Y_winner_xstar(3), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
xlabel(ax_a2, 'CO_2 Emissions [g]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_a2, ['Lost Product [', char(181), 'g]'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', j_color);
ylim(ax_a2, [0, 200]);
set(ax_a2, 'YTick', 0:50:200);
uistack(p_ba2, 'top');
uistack(p_sa2, 'top');

% Subplot 3: E-factor vs Lost Product (Linear 0-200)
ax_a3=axes('Position', [0.69, 0.15, 0.25, 0.68]);
hold(ax_a3, 'on');
box(ax_a3, 'on');
grid(ax_a3, 'on');
set(ax_a3, 'Color', 'w', 'FontSize', 10, 'FontName', 'Arial', 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
if ~isempty(Y_adm_hist)
    scatter(ax_a3, Y_adm_hist(:, 2), Y_adm_hist(:, 3), 25, [0.5, 0.5, 0.5], 'filled');
end
scatter(ax_a3, Y_adm_nsga2(:, 2), Y_adm_nsga2(:, 3), 30, [0.8, 0.2, 0.2], 'filled');
scatter(ax_a3, Y_adm_tsemo(:, 2), Y_adm_tsemo(:, 3), 30, [0.1, 0.4, 0.8], 'filled');
p_ba3=scatter(ax_a3, Y_baseline(2), Y_baseline(3), 95, 'd', 'MarkerFaceColor', [0.1, 0.75, 0.75], 'MarkerEdgeColor', 'k', 'LineWidth', 1.1);
p_sa3=scatter(ax_a3, Y_winner_xstar(2), Y_winner_xstar(3), 140, 'p', 'MarkerFaceColor', [0.95, 0.75, 0.1], 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);
xlabel(ax_a3, 'E-factor [kg_{waste}/mg_{product}]', 'FontWeight', 'bold', 'Color', j_color);
ylabel(ax_a3, ['Lost Product [', char(181), 'g]'], 'FontWeight', 'bold', 'FontSize', 10.5, 'Color', j_color);
ylim(ax_a3, [0, 200]);
set(ax_a3, 'YTick', 0:50:200);
xlim(ax_a3, [18.5, 19.5]);
uistack(p_ba3, 'top');
uistack(p_sa3, 'top');

% Common top legend
if ~isempty(Y_adm_hist)
    lgd8=legend([p_ha, p_na, p_ta, p_ba, p_sa], ...
        {'Historical (Admissible)', 'NSGA-II (Admissible)', 'TS-EMO (Admissible)', 'Default Baseline DMC', 'Optimized DMC x* (w_3=3/4)'}, ...
        'Orientation', 'horizontal');
else
    lgd8=legend([p_na, p_ta, p_ba, p_sa], ...
        {'NSGA-II (Admissible)', 'TS-EMO (Admissible)', 'Default Baseline DMC', 'Optimized DMC x* (w_3=3/4)'}, ...
        'Orientation', 'horizontal');
end
set(lgd8, 'Position', [0.22, 0.88, 0.60, 0.05], 'FontSize', 9, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');




% --- PLOT 9: Parallel Coordinate Plot (Admissible Subset Envelope & Full Top 10 Ranks) ---

n_top=min(10, size(df_admissible_ranked_revised, 1));
n_coords=length(target_cols_Y);

% Raw data of the admissible subset and the top 10 candidates
Y_adm_all_raw=df_admissible{:, target_cols_Y};
Y_top10_raw=df_admissible_ranked_revised{1:n_top, target_cols_Y};
algo_top10=df_admissible_ranked_revised.Algorithm(1:n_top);
score_top10=df_admissible_ranked_revised.TOPSIS_Score_Revised(1:n_top);

% Local Utopia (min) and Nadir (max) bounded strictly within the admissible front
utopia_adm=min(Y_adm_all_raw, [], 1);
nadir_adm=max(Y_adm_all_raw, [], 1);
range_adm=nadir_adm-utopia_adm;
range_adm(range_adm==0)=1.0;

% Normalization relative to the admissible design envelope [0, 1]
Y_adm_all_norm=(Y_adm_all_raw-repmat(utopia_adm, size(Y_adm_all_raw, 1), 1))./repmat(range_adm, size(Y_adm_all_raw, 1), 1);
Y_top10_norm=(Y_top10_raw-repmat(utopia_adm, n_top, 1))./repmat(range_adm, n_top, 1);
Y_base_norm=(Y_baseline-utopia_adm)./range_adm;

coord_labels={'f_1: CO_2 Emissions', 'f_2: E-factor', 'f_3: Lost Product'};

% Wider figure window to comfortably accommodate the full legend on the right
fig9=figure('Name', '3D Top 10 Admissible Parallel Coordinates', 'Color', 'w', 'Units', 'centimeters', 'Position', [1, 1, 36, 18]);
ax9=axes('Parent', fig9);
hold(ax9, 'on'); box(ax9, 'on'); grid(ax9, 'on');

set(ax9, 'Color', 'w', 'FontSize', 12, 'FontName', 'Arial', 'LineWidth', 1.0, 'TickDir', 'in', ...
    'XColor', j_color, 'YColor', j_color, 'GridColor', [0.85, 0.85, 0.85], 'GridAlpha', 0.4);

% 1. Reference horizontal bounds [0 = Best, 1 = Worst within admissible front]
h_utopia=yline(ax9, 0, ':', 'Color', [0.20, 0.60, 0.60], 'LineWidth', 1.8, 'Alpha', 0.85, 'DisplayName', 'Admissible Utopia (Best: 0)');
h_nadir=yline(ax9, 1, ':', 'Color', [0.80, 0.30, 0.30], 'LineWidth', 1.8, 'Alpha', 0.85, 'DisplayName', 'Admissible Nadir (Worst: 1)');

% 2. Background Admissible Pareto Front lines
for p=1:size(Y_adm_all_norm, 1)
    plot(ax9, 1:n_coords, Y_adm_all_norm(p, :), 'Color', [0.88, 0.88, 0.88], 'LineWidth', 0.8, 'HandleVisibility', 'off');
end
h_bg=plot(ax9, NaN, NaN, 'Color', [0.80, 0.80, 0.80], 'LineWidth', 1.2, 'DisplayName', sprintf('Admissible Pareto Front (%d points)', size(Y_adm_all_norm, 1)));

% 3. Vertical axis guidelines and numerical bound labels with units
units_labels={' g', ' kg/mg', [' ' char(181) 'g']};

for v=1:n_coords
    line(ax9, [v, v], [0, 1], 'Color', [0.80, 0.80, 0.80], 'LineStyle', ':', 'LineWidth', 1.0, 'HandleVisibility', 'off');
    text(ax9, v, 1.03, sprintf('Max: %.3g%s', nadir_adm(v), units_labels{v}), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11, 'FontName', 'Arial', 'Color', [0.25, 0.25, 0.25], 'FontWeight', 'bold');
    text(ax9, v, -0.03, sprintf('Min: %.3g%s', utopia_adm(v), units_labels{v}), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 11, 'FontName', 'Arial', 'Color', [0.25, 0.25, 0.25], 'FontWeight', 'bold');
end

% 4. Default Baseline DMC
if all(Y_base_norm >= -0.2 & Y_base_norm <= 1.5)
    plot(ax9, 1:n_coords, Y_base_norm, '--d', 'Color', [0.10, 0.75, 0.75], 'LineWidth', 1.8, 'MarkerSize', 6.5, ...
        'MarkerFaceColor', [0.10, 0.75, 0.75], 'MarkerEdgeColor', 'k', 'DisplayName', 'Default Baseline DMC');
end

% 5. Top Candidates individually tracked in legend with explicit handle ordering
cmap_ranks=parula(n_top+2);

% Pre-allocate handle array for all ranks
handles_list=gobjects(n_top, 1);

% Rank 1 Winner x* plotted first
winner_label=sprintf('Rank 1: Winner x* (%s, C=%.4f)', algo_top10{1}, score_top10(1));
handles_list(1)=plot(ax9, 1:n_coords, Y_top10_norm(1, :), '-p', 'Color', [0.95, 0.75, 0.10], 'LineWidth', 2.2, 'MarkerSize', 9.0, 'MarkerFaceColor', [0.95, 0.75, 0.10], 'MarkerEdgeColor', 'k', 'DisplayName', winner_label);

% Plot alternative compromise candidates in ascending order
for i=2:n_top
    
    line_label=sprintf('Rank %d: %s (C=%.4f)', i, algo_top10{i}, score_top10(i));
    handles_list(i)=plot(ax9, 1:n_coords, Y_top10_norm(i, :), '-o', 'Color', cmap_ranks(i, :), 'LineWidth', 1.5, 'MarkerSize', 5.0, 'MarkerFaceColor', cmap_ranks(i, :), 'DisplayName', line_label);
end

uistack(handles_list(1), 'top');

xlim(ax9, [0.75, n_coords+0.25]);
ylim(ax9, [-0.08, 1.10]);
set(ax9, 'XTick', 1:n_coords, 'XTickLabel', coord_labels, 'FontWeight', 'bold');
ylabel(ax9, 'Normalized Scale on Admissible subset [0 - 1]', 'FontWeight', 'bold', 'FontSize', 12, 'Color', j_color);

% Pass explicit handles array to force exact descending/ascending order in legend
legend_handles=[h_utopia; h_nadir; h_bg; handles_list];

lgd9=legend(ax9, legend_handles, 'Location', 'eastoutside');
set(lgd9, 'FontSize', 10, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');



%% --- 9. Save Visualizations and Finalize Logging ---
disp('Saving publication-ready figures to results directory...');

% Export Figure 1: Hypervolume Convergence
savefig(fig1, fullfile(results_dir, 'Fig1_3D_Hypervolume_Convergence.fig'));
exportgraphics(fig1, fullfile(results_dir, 'Fig1_3D_Hypervolume_Convergence.png'), 'Resolution', 300);

% Export Figure 2: Standalone 3D Pareto Front Comparison
savefig(fig2, fullfile(results_dir, 'Fig2_3D_Pareto_Front_Comparison.fig'));
exportgraphics(fig2, fullfile(results_dir, 'Fig2_3D_Pareto_Front_Comparison.png'), 'Resolution', 300);

% Export Figure 3: Global Consolidated 3D Front
savefig(fig3, fullfile(results_dir, 'Fig3_3D_Global_Consolidated_Front.fig'));
exportgraphics(fig3, fullfile(results_dir, 'Fig3_3D_Global_Consolidated_Front.png'), 'Resolution', 300);

% Export Figure 4: 2D Pairwise Projections Dashboard
savefig(fig4, fullfile(results_dir, 'Fig4_3D_Pairwise_Projections_Dashboard.fig'));
exportgraphics(fig4, fullfile(results_dir, 'Fig4_3D_Pairwise_Projections_Dashboard.png'), 'Resolution', 300);

% Export Figure 5: Wall-Clock Time Comparison
savefig(fig5, fullfile(results_dir, 'Fig5_3D_Time_Comparison_NSGAII_vs_TSEMO.fig'));
exportgraphics(fig5, fullfile(results_dir, 'Fig5_3D_Time_Comparison_NSGAII_vs_TSEMO.png'), 'Resolution', 300);

% Export Figure 6: TS-EMO Computational Time Decomposition
savefig(fig6, fullfile(results_dir, 'Fig6_3D_TSEMO_Cumulative_Time_Decomposition.fig'));
exportgraphics(fig6, fullfile(results_dir, 'Fig6_3D_TSEMO_Cumulative_Time_Decomposition.png'), 'Resolution', 300);

% Export Figure 7: 3D Admissible Pareto Front
savefig(fig7, fullfile(results_dir, 'Fig7_3D_Admissible_Pareto_Front.fig'));
exportgraphics(fig7, fullfile(results_dir, 'Fig7_3D_Admissible_Pareto_Front.png'), 'Resolution', 300);

% Export Figure 8: 2D Pairwise Projections of Admissible Subset
savefig(fig8, fullfile(results_dir, 'Fig8_3D_Admissible_Pairwise_Projections.fig'));
exportgraphics(fig8, fullfile(results_dir, 'Fig8_3D_Admissible_Pairwise_Projections.png'), 'Resolution', 300);

% Export Figure 9: Top 10 Admissible Parallel Coordinates
savefig(fig9, fullfile(results_dir, 'Fig9_3D_Admissible_Top10_Parallel_Coordinates.fig'));
exportgraphics(fig9, fullfile(results_dir, 'Fig9_3D_Admissible_Top10_Parallel_Coordinates.png'), 'Resolution', 300);

fprintf('All 3D figures and reports saved successfully in: %s\n', results_dir);
diary off;

% Strip HTML tags from terminal log file
log_filepath=fullfile(results_dir, '3D_Terminal_Report_Log.txt');
if isfile(log_filepath)
    clean_txt=regexprep(fileread(log_filepath), '</?strong>', '');
    fid=fopen(log_filepath, 'w');
    fwrite(fid, clean_txt);
    fclose(fid);
end






%% --- LOCAL FUNCTIONS ---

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