function [X, load_factor, solar_factor, realised, train_days, test_days] = forecast_history(D)
% Reproducible synthetic hourly records and day-ahead weather inputs.
% The forecasting features contain calendar and issued weather estimates only.
[load_ref, solar_ref] = load_profiles(D);
load_ref = sum(load_ref, 2) / (sum(D.load_kw) / 1000);
days = 100;
train_days = 1:80;
test_days = 81:days;
rng_state = rng;
restore_rng = onCleanup(@() rng(rng_state));
rng(250, 'twister');

hour = repmat((0:D.T-1)', 1, days);
weekend = repmat(ismember(mod(0:days-1, 7), [5 6]), D.T, 1);
temperature = 23 + 5 * sin(2*pi*(1:days)/37) ...
    + 4 * cos(2*pi*(hour-15)/24) + randn(1, days);
transmission = 0.74 + 0.15 * sin(2*pi*(1:days)/17 + 0.6);
local_cloud = transmission + 0.045 * randn(D.T, days);
weather_temp = temperature + randn(D.T, days);
weather_sun = solar_ref .* min(1, max(0, transmission + 0.07 * randn(1, days)));
load_factor = load_ref .* (1 + 0.009 * (temperature - 23) - 0.07 * weekend ...
    + 0.014 * randn(D.T, days));
solar_factor = solar_ref .* min(1, max(0, local_cloud));
X = [hour(:), double(weekend(:)), weather_temp(:), weather_sun(:)];
realised = struct('load_factor', load_factor(:, end), 'pv', solar_factor(:, end));
end
