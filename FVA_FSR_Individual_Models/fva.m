% List of tissues
tissues = {'ED','AD','GN','OO','SK'};

for t = 1:length(tissues)

    tissue = tissues{t};

    fprintf('\n============================\n');
    fprintf('Running FVA for %s\n', tissue);
    fprintf('============================\n');

    % -----------------------------
    % Load models
    % -----------------------------
    CT_data = load(['../models/Individual_models/' tissue '_CT.mat']);
    PC_data = load(['../models/Individual_models/' tissue '_PC.mat']);

    % Get model variable (auto-detect)
    fn_CT = fieldnames(CT_data);
    fn_PC = fieldnames(PC_data);

    CT_n = CT_data.(fn_CT{1});
    PC_n = PC_data.(fn_PC{1});

    % -----------------------------
    % Remove objective
    % -----------------------------
    CT_n.c(:) = 0;
    PC_n.c(:) = 0;

    % -----------------------------
    % Biomass reaction (ONLY that tissue)
    % -----------------------------
    biomass_rxn = 'biomass_maintenance';

    % CT model
    rxnID = find(strcmp(CT_n.rxns, biomass_rxn));
    if ~isempty(rxnID)
        CT_n.lb(rxnID) = 0.1;
    else
        warning('%s not found in CT model', biomass_rxn);
    end

    % PC model
    rxnID = find(strcmp(PC_n.rxns, biomass_rxn));
    if ~isempty(rxnID)
        PC_n.lb(rxnID) = 0.1;
    else
        warning('%s not found in PC model', biomass_rxn);
    end

    % -----------------------------
    % Run FVA (CT)
    % -----------------------------
    fprintf('Running FVA on %s CT model...\n', tissue);
    [minFlux_CT, maxFlux_CT] = fluxVariability(CT_n, 100, 'max', CT_n.rxns);

    fva_CT_table = table(CT_n.rxns, minFlux_CT, maxFlux_CT, ...
        'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});

    writetable(fva_CT_table, ['FVA_' tissue '_CT.csv']);


    % -----------------------------
    % Run FVA (PC)
    % -----------------------------
    fprintf('Running FVA on %s PC model...\n', tissue);
    [minFlux_PC, maxFlux_PC] = fluxVariability(PC_n, 100, 'max', PC_n.rxns);

    fva_PC_table = table(PC_n.rxns, minFlux_PC, maxFlux_PC, ...
        'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});

    writetable(fva_PC_table, ['FVA_' tissue '_PC.csv']);

end

fprintf('\n✅ All FVA runs completed\n');