% ==============================
% FILES FOR 3 MULTI-TISSUE SETS
% ==============================
CT_files = {
    '../models/new_models/MulModel_CT.mat', ...
    '../models/trilochana_models/MulModel_CT.mat', ...
    '../models/Model_CT_LP.mat', ...
    '../models/Old_Models/CT_n.mat'
    };

PC_files = {
    '../models/new_models/MulModel_PC.mat', ...
    '../models/trilochana_models/MulModel_PC.mat', ...
    '../models/Model_PC_LP.mat', ...
    '../models/Old_Models/PC_n.mat'
    };

% ==============================
% BIOMASS REACTIONS
% ==============================
tissueBiomassRxns = {
    'SK_biomass_maintenance', ...
    'AD_biomass_maintenance', ...
    'GN_biomass_maintenance', ...
    'OO_biomass_maintenance', ...
    'EN_biomass_maintenance'
    };

% ==============================
% LOOP OVER 3 SETS
% ==============================
for k = 4

    fprintf('\n===========================\n');
    fprintf('Running Set %d\n', k);
    fprintf('===========================\n');

    %% ===== LOAD MODELS =====
    CT_struct = load(CT_files{k});
    PC_struct = load(PC_files{k});

    % Adjust this if variable names are fixed in your .mat
    fn_CT = fieldnames(CT_struct);
    CT_n = CT_struct.Model_CT_n;

    fn_PC = fieldnames(PC_struct);
    PC_n = PC_struct.Model_PC_n;

    %% ===== REMOVE OBJECTIVE =====
    CT_n.c(:) = 0;
    PC_n.c(:) = 0;

    %% ===== FIX BIOMASS = 0.1 =====
    for i = 1:length(tissueBiomassRxns)

        % CT
        rxnID = find(strcmp(CT_n.rxns, tissueBiomassRxns{i}));
        if ~isempty(rxnID)
            CT_n.lb(rxnID) = 0.1;
        end

        % PC
        rxnID = find(strcmp(PC_n.rxns, tissueBiomassRxns{i}));
        if ~isempty(rxnID)
            PC_n.lb(rxnID) = 0.1;
        end
    end

    %% ===== RUN FVA (FULL MODELS) =====
    fprintf('Running FVA on CT model...\n');
    [minFlux_CT, maxFlux_CT] = fluxVariability(CT_n, 100, 'max', CT_n.rxns);

    fprintf('Running FVA on PC model...\n');
    [minFlux_PC, maxFlux_PC] = fluxVariability(PC_n, 100, 'max', PC_n.rxns);

    %% ===== SAVE FULL FVA (OPTIONAL BUT GOOD) =====
    fva_CT_table = table(CT_n.rxns, minFlux_CT, maxFlux_CT, ...
        'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
    writetable(fva_CT_table, sprintf('FVA_CT_set%d.csv', k));

    fva_PC_table = table(PC_n.rxns, minFlux_PC, maxFlux_PC, ...
        'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
    writetable(fva_PC_table, sprintf('FVA_PC_set%d.csv', k));

    %% ===== EXTRACT COMMON REACTIONS =====
    [commonRxns, idx_CT, idx_PC] = intersect(CT_n.rxns, PC_n.rxns);

    min_CT_common = minFlux_CT(idx_CT);
    max_CT_common = maxFlux_CT(idx_CT);

    min_PC_common = minFlux_PC(idx_PC);
    max_PC_common = maxFlux_PC(idx_PC);

    %% ===== SAVE COMMON COMPARISON =====
    fva_common_table = table(commonRxns, ...
        min_CT_common, max_CT_common, ...
        min_PC_common, max_PC_common, ...
        'VariableNames', {'Reaction', ...
        'CT_Min', 'CT_Max', ...
        'PC_Min', 'PC_Max'});

    writetable(fva_common_table, sprintf('FVA_common_set%d.csv', k));

end