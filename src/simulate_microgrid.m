function [metrics, signals] = simulate_microgrid(D, schedule, load_mw, pv_mw, wind_mw, price)
% Run the aggregate Simulink plant on realised load and renewables.
root = fileparts(fileparts(mfilename('fullpath')));
model = 'smart_grid_ems';
model_file = fullfile(root, 'models', [model '.slx']);
if ~isfile(model_file)
    build_microgrid_model(model_file);
end
if ~bdIsLoaded(model)
    load_system(model_file);
end
time = (0:D.T)' * D.dt;
values = [load_mw, pv_mw + wind_mw, schedule.P_ess_ch, schedule.P_ess_dis];
input_data = [time, [values; values(end,:)]];
capacity = sum(D.ess.energy);
initial = capacity * D.ess.soc_init;
limits = [capacity * D.ess.soc_min, capacity * D.ess.soc_max, sum(D.ess.power), ...
    D.ess.eff_ch, D.ess.eff_dis, D.branches(1,5), D.dt];
sim_input = Simulink.SimulationInput(model);
sim_input = sim_input.setVariable('dispatch_input', input_data);
sim_input = sim_input.setVariable('plant_limits', limits);
sim_input = sim_input.setVariable('initial_energy', initial);
sim_input = sim_input.setVariable('step_hours', D.dt);
sim_input = sim_input.setModelParameter('StopTime', num2str(time(end), 17));
out = sim(sim_input);
log = out.plant_log;
assert(numel(log.Time) == D.T + 1 && max(abs(log.Time(:) - time)) < 1e-9, ...
    'Unexpected Simulink logging times.');
if log.IsTimeFirst
    samples = reshape(log.Data, D.T + 1, []);
else
    samples = reshape(log.Data, [], D.T + 1).';
end
assert(size(samples, 2) == 8, 'Unexpected Simulink signal width.');
signals = samples(1:D.T, :);
buy = signals(:,1);
sell = signals(:,2);
charge = signals(:,3);
discharge = signals(:,4);
unserved = signals(:,5);
renewables_used = signals(:,6);
served = load_mw - unserved;
metrics = struct();
metrics.peak_import_mw = max(buy);
metrics.peak_demand_mw = max(load_mw);
metrics.import_energy_mwh = sum(buy - sell) * D.dt;
metrics.battery_charge_mwh = sum(charge) * D.dt;
metrics.battery_discharge_mwh = sum(discharge) * D.dt;
terminal = samples(end,7);
metrics.battery_efficiency_pct = 100 * (sum(discharge) * D.dt + terminal - initial) ...
    / max(eps, metrics.battery_charge_mwh);
metrics.renewable_share_pct = 100 * sum(renewables_used) / max(eps, sum(served));
metrics.energy_not_served_mwh = sum(unserved) * D.dt;
metrics.loss_of_load_hours = nnz(unserved > 1e-8) * D.dt;
metrics.load_served_pct = 100 * sum(served) / max(eps, sum(load_mw));
metrics.terminal_soc = terminal / capacity;
metrics.max_power_balance_error_mw = max(abs(buy - sell + pv_mw + wind_mw ...
    - signals(:,8) + discharge - charge - served));
% Use actual exchange and battery throughput. Any unserved energy is reported separately.
carbon = schedule.carbon_on * D.market.carbon_price * D.market.carbon_intensity;
metrics.cost_cny = 1000 * (D.dt * sum((price + carbon) .* buy ...
    - price * D.market.sell_discount .* sell + D.ess.cycle_cost * (charge + discharge)) ...
    + schedule.peak_charge * max(buy));
end
