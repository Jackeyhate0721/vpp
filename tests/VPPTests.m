classdef VPPTests < matlab.unittest.TestCase
% VPPTESTS  Correctness verification suite for the VPP project.
%
%   Run with:
%       runtests(fullfile(fileparts(mfilename('fullpath')), 'VPPTests'))
%
%   Every test rebuilds the system data and profiles locally, so the class
%   has no stateful properties to trip over.

    methods (Test)
        % --- Profiles -----------------------------------------------------
        function testLoadShape(testCase)
            D = ieee33_data();
            [P_load, f_pv, ~, price] = load_profiles(D);
            testCase.verifyEqual(size(P_load), [D.T, D.n_buses]);
            testCase.verifyTrue(isvector(f_pv) && all(f_pv >= 0) && all(f_pv <= 1));
            testCase.verifyEqual(length(price), D.T);
        end

        function testPVDaysOnly(testCase)
            D = ieee33_data();
            [~, f_pv, ~, ~] = load_profiles(D);
            hours = (0:D.T-1)';
            testCase.verifyEqual(f_pv(hours < 5), zeros(sum(hours < 5), 1));
            testCase.verifyEqual(f_pv(hours > 18), zeros(sum(hours > 18), 1));
        end

        function testRadialTopology(testCase)
            D = ieee33_data();
            testCase.verifyEqual(D.n_branches, D.n_buses - 1);
            testCase.verifyTrue(all(D.branches(:, 5) > 0));
        end

        % --- Network model ------------------------------------------------
        function testSensitivityRange(testCase)
            D = ieee33_data();
            net = network_build(D);
            testCase.verifyTrue(max(abs(net.A_sens(:))) <= 1 + 1e-9);
        end

        function testSubstationSensitivity(testCase)
            D = ieee33_data();
            net = network_build(D);
            % A 1 MW injection anywhere downstream must draw exactly 1 MW
            % extra import through the substation branch.
            testCase.verifyEqual(net.A_sens(1, 2:end), -ones(1, D.n_buses - 1), ...
                'AbsTol', 1e-9);
            testCase.verifyEqual(net.A_sens(1, 1), 0, 'AbsTol', 1e-12);
        end

        function testFlowsMatchSensitivities(testCase)
            D = ieee33_data();
            net = network_build(D);
            rng(7);
            P = randn(D.n_buses, 1);
            [~, flows] = dc_powerflow(D, P, net);
            testCase.verifyEqual(flows, net.A_sens * P, 'AbsTol', 1e-8);
        end

        function testSlackBalance(testCase)
            D = ieee33_data();
            net = network_build(D);
            [P_load, ~, ~, ~] = load_profiles(D);
            P = -P_load(1, :).';
            P(1) = -sum(P(2:end));
            testCase.verifyEqual(P(1) + sum(P(2:end)), 0, 'AbsTol', 1e-10);
            [~, flows] = dc_powerflow(D, P, net);
            testCase.verifyEqual(flows(1), P(1), 'AbsTol', 1e-10);
        end

        % --- Dispatch -----------------------------------------------------
        function testPowerBalance(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            bal = (opt.p_energy + opt.P_ess_ch) - ...
                  (opt.P_ren + opt.P_ess_dis + opt.P_buy - opt.P_sell);
            testCase.verifyEqual(max(abs(bal)), 0, 'AbsTol', 1e-8);
        end

        function testSocRecursion(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            E_tot = sum(D.ess.energy);
            E = opt.soc * E_tot;
            E_prev = [D.ess.soc_init * E_tot; E(1:D.T-1)];
            dE = E - E_prev;
            dE_rhs = opt.P_ess_ch * D.ess.eff_ch * D.dt - ...
                     opt.P_ess_dis / D.ess.eff_dis * D.dt;
            testCase.verifyEqual(max(abs(dE - dE_rhs)), 0, 'AbsTol', 1e-6);
        end

        function testSocBounds(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            testCase.verifyTrue(all(opt.soc >= D.ess.soc_min - 1e-6));
            testCase.verifyTrue(all(opt.soc <= D.ess.soc_max + 1e-6));
            testCase.verifyEqual(opt.soc(D.T), D.ess.soc_init, 'AbsTol', 1e-6);
        end

        function testNoSimultaneousChDis(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            testCase.verifyTrue(max(opt.P_ess_ch .* opt.P_ess_dis) < 1e-9);
        end

        function testNoSimultaneousBuySell(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            testCase.verifyTrue(max(opt.P_buy .* opt.P_sell) < 1e-9);
        end

        function testOptimumBeatsBaseline(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            base = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'baseline'));
            testCase.verifyLessThan(opt.cost, base.cost + 1e-6);
            testCase.verifyEqual(max(abs(base.P_ess_ch(:))), 0, 'AbsTol', 1e-12);
            testCase.verifyEqual(max(abs(base.P_ess_dis(:))), 0, 'AbsTol', 1e-12);
        end

        function testDispatchDeterministic(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt1 = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            opt2 = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            testCase.verifyEqual(opt1.cost, opt2.cost, 'AbsTol', 1e-9);
            testCase.verifyEqual(opt1.P_ess_ch, opt2.P_ess_ch, 'AbsTol', 1e-9);
        end

        % --- THE REGRESSION TEST THE REVIEWER ASKED FOR -------------------
        function testLpModelMatchesDcPowerflow(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            net = network_build(D);
            w = D.ess.power / sum(D.ess.power);
            ess_bus = D.ess.buses + 1;
            A_flow = net.A_sens(:, ess_bus) * w;

            for t = 1:D.T
                P_fix = -P_load(t, :).';
                for j = 1:numel(D.dg.pv_buses)
                    P_fix(D.dg.pv_buses(j) + 1) = P_fix(D.dg.pv_buses(j) + 1) + ...
                        opt.P_pv(t) * (D.dg.pv_pmax(j) / sum(D.dg.pv_pmax));
                end
                for j = 1:numel(D.dg.wp_buses)
                    P_fix(D.dg.wp_buses(j) + 1) = P_fix(D.dg.wp_buses(j) + 1) + ...
                        opt.P_wp(t) * (D.dg.wp_pmax(j) / sum(D.dg.wp_pmax));
                end
                P_inj = P_fix;
                P_inj(ess_bus) = P_inj(ess_bus) + ...
                    opt.P_ess_dis(t) * w - opt.P_ess_ch(t) * w;
                P_inj(1) = -sum(P_inj(2:end));

                [~, flows, ~] = dc_powerflow(D, P_inj, net);
                F_fix = net.A_sens * P_fix;
                err = max(abs(flows - (F_fix + A_flow * (opt.P_ess_dis(t) - opt.P_ess_ch(t)))));
                testCase.verifyEqual(err, 0, 'AbsTol', 1e-8);
            end
        end

        % --- Voltage feasibility ------------------------------------------
        function testVoltagesInLimits(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            opt = vpp_dispatch(D, P_load, f_pv, f_wp, price, struct('mode', 'optimal'));
            net = network_build(D);
            w = D.ess.power / sum(D.ess.power);
            ess_bus = D.ess.buses + 1;
            for t = 1:D.T
                P_fix = -P_load(t, :).';
                for j = 1:numel(D.dg.pv_buses)
                    P_fix(D.dg.pv_buses(j) + 1) = P_fix(D.dg.pv_buses(j) + 1) + ...
                        opt.P_pv(t) * (D.dg.pv_pmax(j) / sum(D.dg.pv_pmax));
                end
                for j = 1:numel(D.dg.wp_buses)
                    P_fix(D.dg.wp_buses(j) + 1) = P_fix(D.dg.wp_buses(j) + 1) + ...
                        opt.P_wp(t) * (D.dg.wp_pmax(j) / sum(D.dg.wp_pmax));
                end
                P_inj = P_fix;
                P_inj(ess_bus) = P_inj(ess_bus) + opt.P_ess_dis(t) * w - opt.P_ess_ch(t) * w;
                P_inj(1) = -sum(P_inj(2:end));
                [~, ~, vmag] = dc_powerflow(D, P_inj, net);
                testCase.verifyTrue(all(vmag >= 0.90) && all(vmag <= 1.10));
            end
        end

        % --- Uncertainty --------------------------------------------------
        function testUncertaintyConsistency(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            unc = renewable_uncertainty(D, P_load, f_pv, f_wp, price, 0.5);
            testCase.verifyGreaterThanOrEqual(unc.SC.p95, unc.SC.mean);
            testCase.verifyGreaterThanOrEqual(unc.SC.cvar, unc.SC.p95);
            testCase.verifyGreaterThanOrEqual(unc.ROB.p95, unc.ROB.mean);
        end

        function nominalScenarioMatchesDispatch(testCase)
            D = ieee33_data();
            D.dt = 0.5;
            [load, pv, wind, price] = load_profiles(D);
            cfg = struct('dr_share', 0.20, 'price_elast', 0.8, 'peak_charge', 2, 'carbon_on', true);
            opt = vpp_dispatch(D, load, pv, wind, price, cfg);
            rng_before = rng;
            unc = renewable_uncertainty(D, load, pv, wind, price, 0.5, cfg);
            testCase.verifyEqual(unc.nominal_evaluation_cny, opt.cost, 'AbsTol', 1e-6);
            testCase.verifyEqual(rng, rng_before);
            testCase.verifyEqual(sum(opt.P_shift) * D.dt, 0, 'AbsTol', 1e-9);
            testCase.verifyGreaterThan(opt.dr_shifted_mwh, 0);
            testCase.verifyLessThanOrEqual(max(opt.P_shift(price >= D.price_peak_min)), 1e-9);
            testCase.verifyEqual(opt.p_energy + opt.P_ess_ch, ...
                opt.P_ren + opt.P_ess_dis + opt.P_buy - opt.P_sell, 'AbsTol', 1e-8);
        end

        function simulinkPlantBalancesPower(testCase)
            D = ieee33_data();
            [load, pv, wind, price] = load_profiles(D);
            opt = vpp_dispatch(D, load, pv, wind, price);
            [plant, signals] = simulate_microgrid(D, opt, opt.p_energy, opt.P_pv, opt.P_wp, price);
            testCase.verifyEqual(plant.terminal_soc, D.ess.soc_init, 'AbsTol', 1e-8);
            testCase.verifyLessThan(plant.max_power_balance_error_mw, 1e-8);
            testCase.verifyEqual(plant.energy_not_served_mwh, 0, 'AbsTol', 1e-8);
            testCase.verifyEqual(signals(:,3), opt.P_ess_ch, 'AbsTol', 1e-8);
            testCase.verifyEqual(signals(:,4), opt.P_ess_dis, 'AbsTol', 1e-8);
        end

        function testUncertaintyReproducible(testCase)
            D = ieee33_data();
            [P_load, f_pv, f_wp, price] = load_profiles(D);
            u1 = renewable_uncertainty(D, P_load, f_pv, f_wp, price, 0.5);
            u2 = renewable_uncertainty(D, P_load, f_pv, f_wp, price, 0.5);
            testCase.verifyEqual(u1.SC.mean, u2.SC.mean, 'AbsTol', 1e-12);
            testCase.verifyEqual(u1.SC.p95, u2.SC.p95, 'AbsTol', 1e-12);
        end

        % --- Self-healing: 32-bus contingency sweep ----------------------
        % Sweeps every faulted bus and verifies the partition property
        % (restored and shed are disjoint and together cover isolated).
        function testSelfHealing(testCase)
            D = ieee33_data();
            [P_load, ~, ~, ~] = load_profiles(D);
            load_step = P_load(round(D.T / 2), :).';

            for fb = 2:D.n_buses
                r = self_healing(D, fb, load_step);
                testCase.verifyTrue(all(ismember(r.restored, r.isolated)));
                testCase.verifyTrue(all(ismember(r.shed, r.isolated)));
                testCase.verifyEmpty(intersect(r.restored, r.shed));
                testCase.verifyEmpty(setdiff(r.isolated, union(r.restored, r.shed)));
                testCase.verifyGreaterThanOrEqual(r.score, 0);
                testCase.verifyLessThanOrEqual(r.score, 100);
            end
        end

        % --- Artefacts ---------------------------------------------------
        function testSummaryExists(testCase)
            root = fileparts(mfilename('fullpath'));
            f = fullfile(root, '..', 'results', 'summary.json');
            testCase.verifyTrue(isfile(f));
        end
    end

end
