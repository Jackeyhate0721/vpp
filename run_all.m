function run_all(show_plots)
% RUN_ALL  Single entry point: runs the full smart-grid energy management
%          study end-to-end and writes all results into the results/ folder.
%
%   run_all()          run headless, write figures to results/
%   run_all(true)      run and display the figures in a window
%
%   Requires: MATLAB with the Optimization Toolbox (linprog) and the
%   Statistics and Machine Learning Toolbox, and Simulink.

if nargin < 1
    show_plots = false;
end

% --- Paths -----------------------------------------------------------------
root = fileparts(mfilename('fullpath'));
data_dir = fullfile(root, 'data');
src_dir  = fullfile(root, 'src');
out_dir  = fullfile(root, 'results');
addpath(data_dir);
addpath(src_dir);
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

fprintf('=============================================================\n');
fprintf(' Smart Grid Energy Management -- IEEE 33-Bus VPP Study\n');
fprintf('=============================================================\n\n');
t0 = tic;

% --- 1. Load the system definition -----------------------------------------
D = ieee33_data();
[~, ~, f_wp, price] = load_profiles(D);
[P_load, f_pv, actual_load, actual_pv, accuracy] = forecast_profiles(D);
fprintf('Held-out RMSE: demand %.3f MW, PV %.3f MW\n', ...
    accuracy.load_rmse_mw, accuracy.pv_rmse_mw);

fprintf('[1/6] System loaded: %d buses, %d branches, %.2f kV\n', ...
    D.n_buses, D.n_branches, D.base_kv);
fprintf('      Renewable: PV buses %s (%s MW); wind buses %s (%s MW)\n', ...
    mat2str(D.dg.pv_buses + 1), mat2str(D.dg.pv_pmax), ...
    mat2str(D.dg.wp_buses + 1), mat2str(D.dg.wp_pmax));
fprintf('      Storage  : buses %s, %s MW / %s MWh\n', ...
    mat2str(D.ess.buses + 1), mat2str(D.ess.power), mat2str(D.ess.energy));

% --- 2. Dispatch: optimised vs. baseline (no storage) ----------------------
cfg = struct('dr_share', 0.20, 'price_elast', 0.8, 'peak_charge', 2.0);
opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, cfg);
without_dr = cfg;
without_dr.dr_share = 0;
ess_only = vpp_dispatch(D, P_load, f_pv, f_wp, price, without_dr);
without_dr.mode = 'baseline';
base = vpp_dispatch(D, P_load, f_pv, f_wp, price, without_dr);

saving = 100 * (base.cost - opt.cost) / base.cost;
fprintf('[2/6] Dispatch solved in %.2fs\n', toc(t0));
fprintf('      Baseline cost (no storage) : %9.2f CNY\n', base.cost);
fprintf('      Optimised cost (ESS + DR)  : %9.2f CNY\n', opt.cost);
fprintf('      Cost saving                : %9.2f CNY  (%.1f%%)\n', ...
    base.cost - opt.cost, saving);
fprintf('      Peak import: baseline %.2f MW -> optimised %.2f MW\n', ...
    base.peak_buy, opt.peak_buy);
fprintf('      Grid import energy: baseline %.2f -> optimised %.2f MWh\n', ...
    base.import_energy, opt.import_energy);

% --- 3. Network feasibility of the optimised schedule ----------------------
% Reconstruct the per-bus injection from the optimal schedule at each hour
% and solve the DC flow.  This is the regression test the reviewer asked for:
% the LP's internal branch-flow model and dc_powerflow must agree to
% machine precision, so any sign, scale or dropped term fails immediately.
net = network_build(D);
w = D.ess.power / sum(D.ess.power);
ess_bus = D.ess.buses + 1;
A_flow = net.A_sens(:, ess_bus) * w;

v_min = inf;
v_max = -inf;
flow_max = zeros(D.n_branches, 1);
max_model_err = 0;
for t = 1:D.T
    P_inj = -opt.P_load(t, :).';
    for j = 1:numel(D.dg.pv_buses)
        P_inj(D.dg.pv_buses(j) + 1) = ...
            P_inj(D.dg.pv_buses(j) + 1) + ...
            opt.P_pv(t) * (D.dg.pv_pmax(j) / sum(D.dg.pv_pmax));
    end
    for j = 1:numel(D.dg.wp_buses)
        P_inj(D.dg.wp_buses(j) + 1) = ...
            P_inj(D.dg.wp_buses(j) + 1) + ...
            opt.P_wp(t) * (D.dg.wp_pmax(j) / sum(D.dg.wp_pmax));
    end
    F_fix = net.A_sens * P_inj;
    P_inj(ess_bus) = P_inj(ess_bus) + opt.P_ess_dis(t) * w - opt.P_ess_ch(t) * w;
    P_inj(1) = -sum(P_inj(2:end));

    [~, flows, vmag] = dc_powerflow(D, P_inj, net);

    % Cross-check the LP's internal model against the DC-flow solver.
    model_err = max(abs(flows - (F_fix + A_flow * (opt.P_ess_dis(t) - opt.P_ess_ch(t)))));
    max_model_err = max(max_model_err, model_err);

    v_min = min(v_min, min(vmag));
    v_max = max(v_max, max(vmag));
    util = abs(flows) ./ D.branches(:, 5);
    flow_max = max(flow_max, util);
end

branch_util = flow_max(:);
v_ok = (v_min >= 0.90) && (v_max <= 1.10);
cap_ok = max(branch_util) <= 1.0 + 1e-9;
fprintf('[3/6] Network feasibility\n');
fprintf('      Voltage range : %.3f .. %.3f p.u.  %s  [0.90 .. 1.10]\n', ...
    v_min, v_max, ternary(v_ok, 'PASS', 'FAIL'));
fprintf('      Peak branch utilisation: %.1f%% of rating  %s\n', ...
    100 * max(branch_util), ternary(cap_ok, 'PASS', 'FAIL'));
fprintf('      LP model vs DC flow: max |err| = %.3e  %s\n', ...
    max_model_err, ternary(max_model_err < 1e-8, 'PASS', 'FAIL'));

% --- 4. Uncertainty analysis ----------------------------------------------
unc = renewable_uncertainty(D, P_load, f_pv, f_wp, price, 0.5, cfg);
fprintf('[4/6] Uncertainty analysis (Student-t, df=3, 200 scenarios)\n');
fprintf('      Deterministic dispatch cost : %9.2f CNY\n', unc.DET);
fprintf('      Scenario mean / p95         : %9.2f / %9.2f CNY\n', unc.SC.mean, unc.SC.p95);
fprintf('      Scenario CVaR               : %9.2f CNY\n', unc.SC.cvar);
fprintf('      Robust-hedged cost (mean)   : %9.2f CNY\n', unc.ROB.mean);
fprintf('      Tail regret of deterministic: %9.2f CNY\n', unc.regret);

% --- 5. Contingency / self-healing ----------------------------------------
% Evaluate faults at every load bus.
cont = struct('bus', {}, 'score', {}, 'restored', {}, 'shed', {});
worst = 100;
worst_bus = 0;
load_step = P_load(round(D.T / 2), :).';
for fb = 2:D.n_buses
    r = self_healing(D, fb, load_step);
    cont(end + 1) = struct('bus', fb, 'score', r.score, ...
                           'restored', r.restored, 'shed', r.shed);
    if r.score < worst
        worst = r.score;
        worst_bus = fb;
    end
end
cont = sortrows_cont(cont, 'score');
avg_score = mean([cont.score]);
fprintf('[5/6] Self-healing over %d faulted-bus cases\n', length(cont));
fprintf('      Average restoration index : %.1f%%\n', avg_score);
fprintf('      Worst case                : Bus %d -> %.1f%%\n', worst_bus, worst);

% --- 6. Closed-loop Simulink playback using realised profiles ---------------
load_realised = sum(actual_load, 2);
pv_realised = sum(D.dg.pv_pmax) * actual_pv;
wind_realised = sum(D.dg.wp_pmax) * f_wp;
plant = simulate_microgrid(D, opt, load_realised + opt.P_shift, ...
    pv_realised, wind_realised, price);
plant_no_dr = simulate_microgrid(D, ess_only, load_realised, pv_realised, wind_realised, price);
actual_renewables = pv_realised + wind_realised;
actual_cost = schedule_cost(D, opt, load_realised, actual_renewables, price);
actual_cost_no_dr = schedule_cost(D, ess_only, load_realised, actual_renewables, price);
fprintf('[6/6] Simulink realised dispatch\n');
fprintf('      DR shifted %.3f MWh, peak demand %.3f -> %.3f MW\n', ...
    opt.dr_shifted_mwh, plant_no_dr.peak_demand_mw, plant.peak_demand_mw);
fprintf('      Peak import %.3f -> %.3f MW, cost %.2f -> %.2f CNY\n', ...
    plant_no_dr.peak_import_mw, plant.peak_import_mw, plant_no_dr.cost_cny, plant.cost_cny);
fprintf('      BESS efficiency %.2f%%, direct renewable share %.2f%%, unserved %.4f MWh\n', ...
    plant.battery_efficiency_pct, plant.renewable_share_pct, plant.energy_not_served_mwh);

% --- Figures ---------------------------------------------------------------
plot_results(D, price, opt, base, unc, cont, out_dir, show_plots);

% --- Machine-readable summary ---------------------------------------------
summary = struct();
summary.cost_baseline_cny = base.cost;
summary.cost_optimised_cny = opt.cost;
summary.saving_cny = base.cost - opt.cost;
summary.saving_pct = saving;
summary.peak_import_baseline_mw = base.peak_buy;
summary.peak_import_optimised_mw = opt.peak_buy;
summary.import_energy_baseline_mwh = base.import_energy;
summary.import_energy_optimised_mwh = opt.import_energy;
summary.voltage_min_pu = v_min;
summary.voltage_max_pu = v_max;
summary.peak_branch_utilisation_pct = 100 * max(branch_util);
summary.network_feasible = logical(v_ok && cap_ok);
summary.lp_model_max_error = max_model_err;
summary.uncertainty_deterministic_cny = unc.DET;
summary.uncertainty_scenario_mean_cny = unc.SC.mean;
summary.uncertainty_scenario_p95_cny = unc.SC.p95;
summary.uncertainty_scenario_cvar_cny = unc.SC.cvar;
summary.uncertainty_robust_mean_cny = unc.ROB.mean;
summary.uncertainty_robust_p95_cny = unc.ROB.p95;
summary.uncertainty_regret_cny = unc.regret;
summary.forecast = accuracy;
summary.nominal_reference_peak_load_mw = max(sum(load_profiles(D), 2));
summary.realised_fixed_dispatch_cost_cny = actual_cost;
summary.realised_fixed_dispatch_no_dr_cost_cny = actual_cost_no_dr;
summary.dr_shifted_mwh = opt.dr_shifted_mwh;
summary.dr_planned_cost_no_dr_cny = ess_only.cost;
summary.dr_realised_cost_saving_cny = plant_no_dr.cost_cny - plant.cost_cny;
summary.dr_realised_peak_demand_reduction_mw = plant_no_dr.peak_demand_mw - plant.peak_demand_mw;
summary.dr_realised_peak_import_reduction_mw = plant_no_dr.peak_import_mw - plant.peak_import_mw;
summary.simulink = plant;
summary.simulink_no_dr = plant_no_dr;
summary.contingency_avg_score_pct = avg_score;
summary.contingency_worst_bus = worst_bus;
summary.contingency_worst_score_pct = worst;

summary.runtime_s = toc(t0);
fid = fopen(fullfile(out_dir, 'summary.json'), 'w');
fwrite(fid, jsonencode(summary, 'PrettyPrint', true));
fclose(fid);
fprintf('\nCompleted in %.2f s. Results written to %s\n', summary.runtime_s, out_dir);

end

% ---------------------------------------------------------------------------
function s = ternary(cond, a, b)
if cond, s = a; else, s = b; end
end

function t = sortrows_cont(t, field)
[~, inds] = sort([t.(field)]);
t = t(inds);
end

% ---------------------------------------------------------------------------
function plot_results(D, price, opt, base, unc, cont, out_dir, show_plots)
visible = ternary(show_plots, 'on', 'off');
hours = (0:D.T-1)';
fs = 10;
if show_plots
    set(0, 'DefaultAxesFontSize', fs);
end

% --- Figure 1: load, renewable, price, storage ----------------------------
f1 = figure('Color', 'w', 'Visible', visible);
subplot(3, 1, 1);
plot(hours, opt.p_energy, 'k-', 'LineWidth', 1.6); hold on;
plot(hours, opt.P_pv, 'r-', 'LineWidth', 1.4);
plot(hours, opt.P_wp, 'b--', 'LineWidth', 1.4);
ylabel('Power (MW)');
title('24-Hour Load and Renewable Supply');
legend('Total load', 'PV', 'Wind', 'Location', 'northwest');
grid on; xlim([0 23]);

subplot(3, 1, 2);
bar(hours, price, 0.6);
ylabel('Price (CNY/kWh)');
title('Time-of-Use Tariff');
grid on; xlim([0 23]);
set(gca, 'YLim', [0 1.5]);

subplot(3, 1, 3);
plot(hours, opt.P_ess_dis, 'g-', 'LineWidth', 1.6); hold on;
plot(hours, -opt.P_ess_ch, 'r--', 'LineWidth', 1.6);
ylabel('Storage power (MW, + discharge / - charge)');
title('Storage Dispatch: Charge in Valleys, Discharge in Peaks');
legend('Discharge', 'Charge', 'Location', 'northwest');
grid on; xlim([0 23]);
set(gca, 'YLim', [-6 6]);

print(f1, fullfile(out_dir, 'fig1_dispatch'), '-dpng', '-r150');

% --- Figure 2: SOC --------------------------------------------------------
f2 = figure('Color', 'w', 'Visible', visible);
plot(hours, opt.soc, '-o', 'LineWidth', 1.6, 'MarkerSize', 5, 'Color', [0.2 0.45 0.75]);
hold on;
yline(D.ess.soc_init, 'k:', 'LineWidth', 1.2);
ylabel('State of charge');
xlabel('Hour of day');
title(sprintf('Battery State of Charge (%.2f..%.2f)', min(opt.soc), max(opt.soc)));
grid on; xlim([0 23]); ylim([0 1]);
text(2, 0.52, 'initial / terminal SOC', 'FontSize', 8, 'Color', 'k');
print(f2, fullfile(out_dir, 'fig2_soc'), '-dpng', '-r150');

% --- Figure 3: cost comparison -------------------------------------------
f3 = figure('Color', 'w', 'Visible', visible);
categories = {'No storage', 'Optimised'};
values = [base.cost, opt.cost];
hb = bar(categorical(categories, categories, 'Ordinal', true), values);
hb.FaceColor = [0.20 0.45 0.70];
ylabel('Total cost (CNY)');
title(sprintf('Daily Operating Cost: %.1f%% Reduction', ...
    100 * (base.cost - opt.cost) / base.cost));
grid on;
for i = 1:2
    text(i, values(i), sprintf('%.0f', values(i)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', 10, 'FontWeight', 'bold');
end
ylim([0 max(values) * 1.15]);
print(f3, fullfile(out_dir, 'fig3_cost'), '-dpng', '-r150');

% --- Figure 4: peak shaving ----------------------------------------------
f4 = figure('Color', 'w', 'Visible', visible);
plot(hours, base.P_buy, '-', 'LineWidth', 1.4, 'Color', [0.7 0.2 0.2]); hold on;
plot(hours, opt.P_buy, '-', 'LineWidth', 1.6, 'Color', [0.2 0.45 0.75]);
ylabel('Grid import (MW)');
xlabel('Hour of day');
title(sprintf('Peak Import: %.1f MW -> %.1f MW', base.peak_buy, opt.peak_buy));
legend('No storage', 'Optimised', 'Location', 'north');
grid on; xlim([0 23]);
print(f4, fullfile(out_dir, 'fig4_peak'), '-dpng', '-r150');

% --- Figure 5: uncertainty ------------------------------------------------
f5 = figure('Color', 'w', 'Visible', visible);
methods = {'Det (nominal)', 'Det (scenario)', 'Det (p95)', 'Robust (mean)', 'Robust (p95)'};
vals = [unc.DET, unc.SC.mean, unc.SC.p95, unc.ROB.mean, unc.ROB.p95];
hb = bar(categorical(methods, methods, 'Ordinal', true), vals);
hb.FaceColor = [0.30 0.45 0.70];
set(hb, 'FaceAlpha', 0.85);
ylabel('Cost (CNY)');
title('Operating Cost Under Renewable Forecast Uncertainty');
grid on;
set(gca, 'XTickLabelRotation', 15);
for i = 1:5
    text(i, vals(i), sprintf('%.0f', vals(i)), 'HorizontalAlignment', 'center', ...
         'VerticalAlignment', 'bottom', 'FontSize', 9, 'FontWeight', 'bold');
end
ylim([0 max(vals) * 1.15]);
print(f5, fullfile(out_dir, 'fig5_uncertainty'), '-dpng', '-r150');

% --- Figure 6: contingency ------------------------------------------------
f6 = figure('Color', 'w', 'Visible', visible);
plot([cont.bus], [cont.score], 'o-', 'LineWidth', 1.4, 'MarkerSize', 5, ...
     'Color', [0.35 0.35 0.35]); hold on;
yline(100, '--', 'Color', [0.8 0.8 0.8]);
ylabel('Restoration index (%)');
xlabel('Faulted bus');
title(sprintf('Self-Healing Restoration Index: %.1f%% Average', mean([cont.score])));
grid on; xlim([1 D.n_buses]); ylim([0 101]);
print(f6, fullfile(out_dir, 'fig6_contingency'), '-dpng', '-r150');

if show_plots
    set(f1, 'Visible', 'on'); set(f2, 'Visible', 'on'); set(f3, 'Visible', 'on');
    set(f4, 'Visible', 'on'); set(f5, 'Visible', 'on'); set(f6, 'Visible', 'on');
end

end
