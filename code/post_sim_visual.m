function post_sim_visual(t_Di, Di_data, t_D_sp, D_sp_data, D_sp_tol, Lost_Volume_uL, Lost_Mass_Grams, Energy_J, CO2_emissions_kg, Total_Waste_Grams, Total_Product_Mass_Grams, E_factor_dimless, E_factor_kg_mg, t_flows, flows_data, t_sp, C_Ag_vec, C_SC_vec, C_TA_vec, T_sim_end, t_step1, t_step2, D_sp_initial, D_sp_step1, D_sp_step2, D_sp_values, Total_Runtime, run_tag)
    % =========================================================================
    % FUNCTION: post_sim_visual.m
    % AUTHOR: Georgios S. Mikedakis
    % UNIVERSITY: National Technical University of Athens (NTUA)
    % SCHOOL: School of Chemical Engineering
    % SUPERVISOR: Prof. Haralambos Sarimveis
    % CO-SUPERVISOR: Dr. Athanassios Nikolakopoulos
    % DIPLOMA THESIS: Application of the Safety and Sustainability by Design 
    %                 (SSbD) Framework to MPC Tuning in Nanoparticle 
    %                 Manufacturing using Bayesian Multi-objective Optimization
    %
    % DESCRIPTION: Generates publication-ready figures for closed-loop dynamic 
    % tracking performance, manipulated pump flow rates, and inlet reagent 
    % concentrations. Displays comprehensive SSbD metrics in the command window 
    % and exports vector (.fig) and high-resolution (.png) graphical assets.
    % =========================================================================


    %% ---Display Results---
    fprintf('\n');
    fprintf('--------------------------------------------------------------------\n');
    fprintf('---------------CLOSED LOOP RESULTS (Dynamic Setpoint)---------------\n');
    fprintf('--------------------------------------------------------------------\n');
    fprintf('Acceptance Range             : +/- %.2f%% of current target\n', D_sp_tol*100);
    fprintf('Lost Volume (AgNO3 Solution) : %.2f mL\n', Lost_Volume_uL/1000);
    fprintf('Lost Product (AgNPs)         : %.4f mg\n', Lost_Mass_Grams*1e3);
    fprintf('                             : %.2f μg\n', Lost_Mass_Grams*1e6);
    fprintf('--------------------------------------------------------------------\n');
    fprintf('\n');

    fprintf('--------------------Energy Consumption Assessment-------------------\n');
    fprintf('Energy Deviation             : %.2f Joules\n', Energy_J);
    if Energy_J>0
        fprintf('Evaluation                   : DMC increased energy usage by %.2f J.\n', Energy_J);
    else
        fprintf('Evaluation                   : DMC saved %.2f J of energy.\n', abs(Energy_J));
    end
    fprintf('--------------------------------------------------------------------\n');

    fprintf('\n');
    fprintf('---------------------Carbon Footprint Assessment--------------------\n');
    fprintf('CO2 Emissions Deviation      : %.4e kg CO2\n', CO2_emissions_kg);
    if CO2_emissions_kg>0
        fprintf('Evaluation                   : DMC increased emissions by %.4e kg.\n', CO2_emissions_kg);
    else
        fprintf('Evaluation                   : DMC saved %.4e kg of CO2.\n', abs(CO2_emissions_kg));
    end
    fprintf('--------------------------------------------------------------------\n');

    fprintf('\n'); 
    fprintf('--------------Environmental Factor (E-factor) Assessment------------\n');
    fprintf('Total Waste Produced         : %.2f g\n', Total_Waste_Grams);
    fprintf('Total Product Produced       : %.2f mg\n', Total_Product_Mass_Grams*1000);
    fprintf('E-factor (dimensionless)     : %.2e (g_waste/g_product)\n', E_factor_dimless);
    fprintf('E-factor (scaled unit)       : %.2f kg_waste/mg_product\n', E_factor_kg_mg);
    fprintf('--------------------------------------------------------------------\n');


    %% ---Plotting Results Section---
    % Set global LaTeX interpreters for publication consistency
    set(groot, 'defaultTextInterpreter', 'latex');
    set(groot, 'defaultLegendInterpreter', 'latex');
    set(groot, 'defaultAxesTickLabelInterpreter', 'latex');

    fig_width=18;
    fig_height=12;
    font_size=10;
    j_color=[0.15, 0.15, 0.15];
    

    %---Plot 1: Control Performance (Mean Diameter Tracking)---
    hFig1=figure('Name', 'Control Performance', 'Units', 'centimeters', 'Position', [2, 2, fig_width, fig_height], 'Color', 'w');
    ax1=axes('Parent', hFig1);
    hold(ax1, 'on');
    set(ax1, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color);
    plot(t_Di/60, Di_data, 'Color', [0, 0.45, 0.74], 'LineWidth', 2, 'DisplayName', 'Mean Diameter $\bar{D}$');
    stairs(t_D_sp/60, D_sp_data, 'Color', [0.3, 0.3, 0.3], 'LineStyle', '--', 'LineWidth', 1.5, 'DisplayName', 'Setpoint $\bar{D}_{\mathrm{sp}}$');
    t_lim_h=[0, t_step1, t_step1, t_step2, t_step2, T_sim_end]/60;
    val_up=(1+D_sp_tol)*[D_sp_initial, D_sp_initial, D_sp_step1, D_sp_step1, D_sp_step2, D_sp_step2];
    val_low=(1-D_sp_tol)*[D_sp_initial, D_sp_initial, D_sp_step1, D_sp_step1, D_sp_step2, D_sp_step2];
    plot(t_lim_h, val_up, 'Color', [0.8, 0, 0], 'LineStyle', ':', 'LineWidth', 1.2, 'DisplayName', ['Tolerance Bounds ($\pm ', num2str(D_sp_tol*100), '\%$)']);
    plot(t_lim_h, val_low, 'Color', [0.8, 0, 0], 'LineStyle', ':', 'LineWidth', 1.2, 'HandleVisibility', 'off');
    xlabel('\textbf{Time}~$t$~\textbf{(h)}', 'Color', j_color);
    xticks(0:2:T_sim_end/60);
    ylabel('\textbf{Mean Diameter}~$\bar{D}$~\textbf{(nm)}', 'Color', j_color);
    grid(ax1, 'on');
    set(ax1, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
    xlim([0, T_sim_end/60]);
    ylim([min([Di_data(:); val_low(:)])*0.85, max([Di_data(:); val_up(:)])*1.15]);
    lgd1=legend(ax1, 'Location', 'northeast');
    set(lgd1, 'FontSize', font_size-1, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');
    

    %---Plot 2: Manipulated Variables (Pump Flow rates)---
    hFig2=figure('Name', 'Pump Flowrates', 'Units', 'centimeters', 'Position', [4, 4, fig_width, fig_height], 'Color', 'w');
    ax2=axes('Parent', hFig2);
    hold(ax2, 'on');
    set(ax2, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'LineWidth', 1.2, 'TickDir', 'in', 'XColor', j_color, 'YColor', j_color);
    colors=lines(6);
    for p=1:6
        % Associate each pump index with its respective manipulated variable u_i
        plot(ax2, t_flows/60, flows_data(:, p), 'Color', colors(p, :), 'LineWidth', 1.5, 'DisplayName', ['Pump ', num2str(p), ' ($u_', num2str(p), '$)']);
    end
    ylim(ax2, [min(flows_data(:))*0.9, max(flows_data(:))*1.1]);
    xlabel('\textbf{Time}~$t$~\textbf{(h)}', 'Color', j_color);
    xticks(0:2:T_sim_end/60);
    ylabel('\textbf{Volumetric Flow Rate}~$u_i$~\textbf{(}$\mu\mathrm{L/min}$\textbf{)}', 'Color', j_color);
    grid(ax2, 'on');
    set(ax2, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
    xlim([0, T_sim_end/60]);
    lgd2=legend(ax2, 'Location', 'northeast', 'NumColumns', 2);
    set(lgd2, 'FontSize', font_size-2, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');


    %---Plot 3: Concentrations & Disturbances (Dual Axis in mmol/L)---
    hFig3=figure('Name', 'Inlet Concentrations', 'Units', 'centimeters', 'Position', [6, 6, fig_width, fig_height], 'Color', 'w');
    ax3=axes('Parent', hFig3);
    hold(ax3, 'on');
    set(ax3, 'Color', 'w', 'FontSize', font_size, 'FontName', 'Arial', 'Box', 'on', 'LineWidth', 1.2, 'TickDir', 'in');
    
    %---Left Axis: Silver Nitrate (mmol/L)---
    yyaxis left
    plot(t_sp/60, C_Ag_vec, 'Color', [0.75, 0.25, 0], 'LineWidth', 2.0, 'DisplayName', 'Silver Nitrate~($C_{\mathrm{AgNO}_3}$)');
    ylabel('\textbf{Precursor Concentration}~$C_{\mathrm{AgNO}_3}$~\textbf{(mmol/L)}', 'Color', [0.75, 0.25, 0]);
    set(ax3, 'YColor', [0.75, 0.25, 0]);
    ylim([4e-4, 7e-4]);
    yticks(4e-4:0.5e-4:7e-4);
    
    %---Right Axis: Sodium Citrate & Tannic Acid (mmol/L)---
    yyaxis right
    plot(t_sp/60, C_SC_vec, 'Color', [0.1, 0.6, 0.2], 'LineStyle', '--', 'LineWidth', 1.8, 'DisplayName', 'Sodium Citrate~($C_{\mathrm{SC}}$)');
    plot(t_sp/60, C_TA_vec, 'Color', [0.45, 0.1, 0.6], 'LineStyle', '-', 'LineWidth', 1.8, 'DisplayName', 'Tannic Acid~($C_{\mathrm{TA}}$)');
    ylabel('\textbf{Reagent Concentrations}~$C_{\mathrm{SC}}, C_{\mathrm{TA}}$~\textbf{(mmol/L)}', 'Color', j_color);
    set(ax3, 'YColor', j_color);
    ylim([0.014, 0.026]);
    yticks(0.014:0.002:0.026);
    
    %---Common X-Axis Settings---
    xlabel('\textbf{Time}~$t$~\textbf{(h)}', 'Color', j_color);
    set(ax3, 'XColor', j_color);
    xlim([0, T_sim_end/60]);
    xticks(0:2:T_sim_end/60);
    
    grid(ax3, 'on');
    set(ax3, 'GridColor', [0.8, 0.8, 0.8], 'GridAlpha', 0.3);
    
    lgd3=legend(ax3, 'Location', 'northeast', 'NumColumns', 1);
    set(lgd3, 'FontSize', font_size-1, 'TextColor', j_color, 'EdgeColor', [0.9, 0.9, 0.9], 'Color', 'w');

    
    %---Execution Time---
    fprintf('\nTotal Simulation & Evaluation Time: %.1f minutes\n', Total_Runtime/60);


    % Create output directory for figures (shared with Excel/log/mat via run_tag)
    fig_folder=run_tag;
    if ~exist(fig_folder, 'dir')
        mkdir(fig_folder);
    end

    % Export Figure 1 (Diameter Tracking)
    savefig(hFig1, fullfile(fig_folder, ['diameter_', run_tag, '_fig.fig']));
    exportgraphics(hFig1, fullfile(fig_folder, ['diameter_', run_tag, '.png']), 'Resolution', 300);

    % Export Figure 2 (Pump Flowrates)
    savefig(hFig2, fullfile(fig_folder, ['flows_', run_tag, '_fig.fig']));
    exportgraphics(hFig2, fullfile(fig_folder, ['flows_', run_tag, '.png']), 'Resolution', 300);

    % Export Figure 3 (Inlet Concentrations)
    savefig(hFig3, fullfile(fig_folder, ['concentrations_', run_tag, '_fig.fig']));
    exportgraphics(hFig3, fullfile(fig_folder, ['concentrations_', run_tag, '.png']), 'Resolution', 300);

    % Reset root LaTeX interpreters to default factory settings
    set(groot, 'defaultTextInterpreter', 'remove');
    set(groot, 'defaultLegendInterpreter', 'remove');
    set(groot, 'defaultAxesTickLabelInterpreter', 'remove');
end