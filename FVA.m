% Load the CT and PC models
Model_CT_n = load('models/new_models/MulModel_CT.mat'); 
CT_n = Model_CT_n.Model_CT_n;

Model_PC_n = load('models/new_models/MulModel_PC.mat'); 
PC_n = Model_PC_n.Model_PC_n;

% Ensure no enforced objective
CT_n.c(:) = 0;
PC_n.c(:) = 0;

% Define biomass maintenance reactions for 5 tissues
tissueBiomassRxns = {
    'SK_biomass_maintenance', ...
    'AD_biomass_maintenance', ...
    'GN_biomass_maintenance', ...
    'OO_biomass_maintenance', ...
    'EN_biomass_maintenance' ...
};

% Fix biomass maintenance flux = 0.1 for CT model
for i = 1:length(tissueBiomassRxns)
    rxnID = find(strcmp(CT_n.rxns, tissueBiomassRxns{i}));
    if ~isempty(rxnID)
        CT_n.lb(rxnID) = 0.1;
    else
        warning('%s not found in CT model', tissueBiomassRxns{i});
    end
end

% Fix biomass maintenance flux = 0.1 for PC model
for i = 1:length(tissueBiomassRxns)
    rxnID = find(strcmp(PC_n.rxns, tissueBiomassRxns{i}));
    if ~isempty(rxnID)
        PC_n.lb(rxnID) = 0.1;
    else
        warning('%s not found in PC model', tissueBiomassRxns{i});
    end
end

% Run FVA on CT model
fprintf('Running FVA on CT model...\n');
[minFlux_CT, maxFlux_CT] = fluxVariability(CT_n, 100, 'max', CT_n.rxns);

% Convert to table and save
fva_CT_table = table(CT_n.rxns, minFlux_CT, maxFlux_CT, ...
    'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
writetable(fva_CT_table, 'FVA-results-with-bm-CT.csv');

% Run FVA on PC model
fprintf('Running FVA on PC model...\n');
[minFlux_PC, maxFlux_PC] = fluxVariability(PC_n, 100, 'max', PC_n.rxns);

% Convert to table and save
fva_PC_table = table(PC_n.rxns, minFlux_PC, maxFlux_PC, ...
    'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
writetable(fva_PC_table, 'FVA-results-with-bm-PC.csv');
