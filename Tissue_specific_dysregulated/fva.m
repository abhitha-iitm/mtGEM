% Load the CT and PC models
Model_CT_n = load('../models/Old_models/CT_n.mat'); 
CT_n = Model_CT_n.Model_CT_n;

Model_PC_n = load('../models/Old_models/PC_n.mat'); 
PC_n = Model_PC_n.Model_PC_n;

% Ensure objective function is zero (no enforced objective)
CT_n.c(:) = 0;
PC_n.c(:) = 0;

% Run FVA on CT model
fprintf('Running FVA on CT model...\n');
[minFlux_CT, maxFlux_CT] = fluxVariability(CT_n, 100, 'max', CT_n.rxns);

% Convert to table and save
fva_CT_table = table(CT_n.rxns, minFlux_CT, maxFlux_CT, ...
    'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
writetable(fva_CT_table, 'FVA_CT_noObjective.csv');

% Run FVA on PC model
fprintf('Running FVA on PC model...\n');
[minFlux_PC, maxFlux_PC] = fluxVariability(PC_n, 100, 'max', PC_n.rxns);

% Convert to table and save
fva_PC_table = table(PC_n.rxns, minFlux_PC, maxFlux_PC, ...
    'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
writetable(fva_PC_table, 'FVA_PC_noObjective.csv');

% Save tables as MAT files
save('FVA_CT_table.mat', 'fva_CT_table');
save('FVA_PC_table.mat', 'fva_PC_table');

save('FVA_complete_results.mat', 'fva_CT_table', 'fva_PC_table', 'minFlux_CT', 'maxFlux_CT', 'minFlux_PC', 'maxFlux_PC');

 