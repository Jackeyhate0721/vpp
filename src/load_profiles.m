function [P_load, f_pv, f_wp, price] = load_profiles(D)
% LOAD_PROFILES  Generate the 24-hour demand, generation and price profiles.
%
%   [P_load, f_pv, f_wp, price] = load_profiles(D)
%
%   P_load : D.T x D.n_buses, active load at every bus, MW
%   f_pv   : D.T x 1, PV capacity factor (0..1)
%   f_wp   : D.T x 1, wind capacity factor (0..1)
%   price  : D.T x 1, time-of-use price, CNY/kWh
%
%   Hour h in D is an integer step 1..D.T, corresponding to the clock hour
%   (h-1).  Profiles are deterministic closed-form curves so that results are
%   exactly reproducible without any external data files.

hours = (0:D.T-1)';          % clock hour for each step, 0..23

% --- Demand: twin peaks (evening peak, morning shoulder) --------------------
load_factor = 0.55 ...
            + 0.35 * exp(-((hours - 19).^2) / (2 * 3.0^2)) ...
            + 0.25 * exp(-((hours - 8).^2) / (2 * 2.0^2));
load_factor = max(0.55, load_factor);

P_load = bsxfun(@times, load_factor, D.load_kw' / 1000);   % T x n_buses, MW

% --- Photovoltaic: bell-shaped solar resource, clipped to daylight --------
f_pv = max(0, sin(pi * (hours - 5) / 13)) .* (hours >= 5 & hours <= 18);

% --- Wind: no diurnal pattern, quasi-stationary with slow swing -----------
f_wp = 0.30 + 0.22 * sin(2*pi*hours/24 + 1.1) + 0.10 * sin(2*pi*hours/6 + 0.4);
f_wp = max(0, min(1, f_wp));

% --- Time-of-use price -----------------------------------------------------
price = D.tariff;

end
