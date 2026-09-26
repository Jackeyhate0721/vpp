function D = ieee33_data()
% IEEE33_DATA  Single source of truth for all system data used by this project.
%
%   D = ieee33_data() returns a struct holding network topology, base data,
%   time-of-use tariffs, distributed generation and storage parameters.
%
%   Every other module in this repository calls this function instead of
%   re-declaring constants, so a parameter change propagates everywhere.

% --------------------------------------------------------------------------
% Network topology -- IEEE 33-bus radial distribution test feeder.
% Bus numbering is 0-based (Bus 0 = substation) to match the standard test
% feeder data; all scripts in this repository add 1 before indexing.
% --------------------------------------------------------------------------
D.n_buses = 33;
D.n_branches = 32;
D.base_kv = 12.66;
D.base_mva = 10.0;
D.z_base = D.base_kv^2 / D.base_mva;

% [from, to, r (ohm), x (ohm), branch_capacity (MVA)]
% Capacities are sized to the downstream load they carry (see README),
% so every branch can host its demand at ~60-80% loading.
D.branches = [
     0,  1,  0.0922, 0.0477, 7.00;
     1,  2,  0.4930, 0.2511, 6.00;
     2,  3,  0.3660, 0.1864, 4.20;
     3,  4,  0.3811, 0.1941, 3.98;
     4,  5,  0.8190, 0.7070, 3.85;
     5,  6,  0.1872, 0.6188, 2.02;
     6,  7,  1.7114, 1.2351, 1.64;
     7,  8,  1.0300, 0.7400, 1.27;
     8,  9,  1.0400, 0.7400, 1.15;
     9, 10,  0.1966, 0.0650, 1.04;
    10, 11, 0.3744, 0.1238, 0.96;
    11, 12, 1.4680, 1.1550, 0.84;
    12, 13, 0.5416, 0.7129, 0.73;
    13, 14, 0.5910, 0.5260, 0.51;
    14, 15, 0.7463, 0.5450, 0.40;
    15, 16, 1.2890, 1.7210, 0.40;
    16, 17, 0.7320, 0.5740, 0.40;
     1, 18,  0.1640, 0.1565, 0.68;
    18, 19, 1.5042, 1.3554, 0.51;
    19, 20, 0.4095, 0.4784, 0.40;
    20, 21, 0.7089, 0.9373, 0.40;
     2, 22,  0.4512, 0.3083, 1.74;
    22, 23, 0.8980, 0.7091, 1.57;
    23, 24, 0.8960, 0.7011, 0.79;
     5, 25,  0.2030, 0.1034, 1.72;
    25, 26, 0.2842, 0.1447, 1.61;
    26, 27, 1.0590, 0.9337, 1.50;
    27, 28, 0.8042, 0.7006, 1.39;
    28, 29, 0.5075, 0.2585, 1.16;
    29, 30, 0.9744, 0.9630, 0.79;
    30, 31, 0.3105, 0.3619, 0.51;
    31, 32, 0.3410, 0.5302, 0.40];

% Normal (base) load at each bus, kW. Bus 0 carries no load.
% Loads are scaled up by 1.5x from the standard IEEE 33-bus data to represent
% a heavily loaded industrial feeder, ensuring the system has significant
% grid import needs even with renewable generation.
D.load_kw = [0;100;90;120;60;60;200;200;60;60;45;60;60;120;60;60;60;90;90;90;90;90;90;420;420;60;60;60;120;200;150;210;60] * 1.5;
D.pf = 0.9;

% --------------------------------------------------------------------------
% Time-of-use tariff, CNY/kWh. Index is hour of day 0..23.
% --------------------------------------------------------------------------
D.tariff = [0.20; 0.35; 0.35; 0.35; 0.35; 0.35; ...
            0.75; 0.75; 1.20; 1.20; 0.20; 0.20; ...
            0.20; 0.75; 0.75; 0.75; 0.75; 1.20; ...
            1.20; 1.35; 1.35; 1.20; 1.20; 0.75];
D.price_valley_max = 0.40;   % below this the storage is dispatched to charge
D.price_peak_min = 0.90;     % above this the storage is dispatched to discharge

% --------------------------------------------------------------------------
% Distributed generation. Buses are 0-based as in D.branches.
% --------------------------------------------------------------------------
D.dg = struct();
D.dg.pv_buses = [7; 13; 25];
D.dg.pv_pmax  = [0.8; 0.6; 0.4];        % MW AC capacity, sized to local branch rating
D.dg.wp_buses = [17; 29];
D.dg.wp_pmax  = [0.5; 0.3];             % MW capacity
D.dg.pv_uncertainty = 0.20;             % std-dev of forecast error, relative
D.dg.wp_uncertainty = 0.25;

% --------------------------------------------------------------------------
% Battery energy storage system (BESS). Distributed across the feeder.
% --------------------------------------------------------------------------
D.ess = struct();
D.ess.buses = [1; 2; 3; 5];             % placed on the high-capacity main feeder
D.ess.energy = [5; 5; 5; 5];            % MWh rated energy (4h duration)
D.ess.power  = [1.25; 1.25; 1.25; 1.25];% MW rated power, limited by feeder capacity
D.ess.eff_ch = 0.95;
D.ess.eff_dis = 0.95;
D.ess.soc_min = 0.10;
D.ess.soc_max = 0.90;
D.ess.soc_init = 0.30;
D.ess.cycle_cost = 0.001;               % CNY/kWh of throughput (cycle ageing)

% --------------------------------------------------------------------------
% Market and carbon pricing.
% --------------------------------------------------------------------------
D.market = struct();
D.market.sell_discount = 0.5;           % export is remunerated at half of import price
D.market.carbon_price = 0.0581;         % CNY/kg CO2
D.market.carbon_intensity = 0.05;       % t CO2 per MWh imported from grid

% --------------------------------------------------------------------------
% Contingency data -- tie switches (normally open) used by the self-healing
% routine. Buses are 0-based.
% --------------------------------------------------------------------------
D.tie_switches = [9,22; 10,16; 13,23; 19,32; 26,30];
% Explicit tie-switch ratings, MVA.  A tie is rated to the smaller of the
% branches on either side of it, since the re-energising path must not push
% more than the smallest link in the island can carry.
D.tie_cap_mva = [1.04; 0.84; 0.73; 0.79; 0.51];

% --------------------------------------------------------------------------
% Simulation horizon.
% --------------------------------------------------------------------------
D.T = 24;          % hours
D.dt = 1.0;        % hour

end
