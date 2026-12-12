function [load_mw, pv, actual_load, actual_pv, accuracy] = forecast_profiles(D, retrain)
% Fit compact regression ensembles or load the submitted model from disk.
if nargin < 2
    retrain = false;
end
[X, load_factor, pv_factor, actual, train_days, test_days] = forecast_history(D);
model_path = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', 'forecast_models.mat');
if retrain || ~isfile(model_path)
    train = (train_days - 1) * D.T + (1:D.T)';
    train = train(:);
    rng_state = rng;
    restore_rng = onCleanup(@() rng(rng_state));
    rng(250, 'twister');
    tree = templateTree('MaxNumSplits', 45, 'MinLeafSize', 8);
    load_model = compact(fitrensemble(X(train,:), load_factor(train), ...
        'Method', 'LSBoost', 'Learners', tree, 'NumLearningCycles', 100, 'LearnRate', 0.1));
    pv_model = compact(fitrensemble(X(train,:), pv_factor(train), ...
        'Method', 'LSBoost', 'Learners', tree, 'NumLearningCycles', 100, 'LearnRate', 0.1));
    save(model_path, 'load_model', 'pv_model');
else
    models = load(model_path, 'load_model', 'pv_model');
    load_model = models.load_model;
    pv_model = models.pv_model;
end
test = (test_days - 1) * D.T + (1:D.T)';
test = test(:);
features = X(test, :);
pred_load = max(0, predict(load_model, features));
pred_pv = min(1, max(0, predict(pv_model, features)));
pred_pv(features(:,4) == 0) = 0;
scale_load = sum(D.load_kw) / 1000;
scale_pv = sum(D.dg.pv_pmax);
accuracy = struct('load_rmse_mw', sqrt(mean((pred_load - load_factor(test)).^2)) * scale_load, ...
    'pv_rmse_mw', sqrt(mean((pred_pv - pv_factor(test)).^2)) * scale_pv, ...
    'train_days', numel(train_days), 'test_days', numel(test_days));
study = numel(test) - D.T + (1:D.T);
load_mw = pred_load(study) * (D.load_kw(:).' / 1000);
pv = pred_pv(study);
actual_load = actual.load_factor * (D.load_kw(:).' / 1000);
actual_pv = actual.pv;
end
