function [cost, buy, sell] = schedule_cost(D, sch, p_energy, P_ren, price)
% Evaluate fixed storage and demand response against one or more realisations.
% p_energy is the original demand before applying the scheduled shift.
net = p_energy + sch.P_shift + sch.P_ess_ch - sch.P_ess_dis - P_ren;
buy = max(net, 0);
sell = max(-net, 0);
carbon = sch.carbon_on * D.market.carbon_price * D.market.carbon_intensity;
energy_cost = sum(buy .* (price + carbon) - sell .* (price * D.market.sell_discount), 1);
cost = 1000 * (D.dt * energy_cost + sch.peak_charge * max(buy, [], 1)) + sch.cycle_cost_cny;
end
