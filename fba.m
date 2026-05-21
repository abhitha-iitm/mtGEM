
load('./models/Old_models/CT_n.mat');
load('./models/Old_models/PC_n.mat');

diets = {'EU','glutenFree', 'vegetarian', 'highfiber', 'mediterranean', 'type2diabetes', 'unhealthy', 'vegan', 'highprotein'};

results_summary = table();

for diet_idx = 1:length(diets)
    dietName = diets{diet_idx};
    dietPath = ['../data/' dietName '.tsv'];
  
    
    fprintf('=== FBA BEFORE APPLYING DIET ===\n');
    % Test PC base model BEFORE diet
    biomass_idx_PC_base = find(contains(Model_PC_n.rxns, 'biomass_reaction', 'IgnoreCase', true));
    fprintf('Found %d biomass reactions in PC base model\n', length(biomass_idx_PC_base));

    % Store before diet results
    before_PC = [];
    before_CT = [];
    biomass_names = {};

    for j = 1:length(biomass_idx_PC_base)
        biomass_rxn = Model_PC_n.rxns{biomass_idx_PC_base(j)};
        biomass_names{j} = biomass_rxn;
        fprintf('  Testing biomass %d: %s\n', j, biomass_rxn);
        
        % PC model before diet
        model_temp = changeObjective(Model_PC_n, biomass_rxn);
        sol_temp = optimizeCbModel(model_temp);
        before_PC(j) = sol_temp.f;
        fprintf('    PC Status: %d | Biomass: %.6f\n', sol_temp.stat, sol_temp.f);
        
        % CT model before diet
        model_temp = changeObjective(Model_CT_n, biomass_rxn);
        sol_temp = optimizeCbModel(model_temp);
        before_CT(j) = sol_temp.f;
        fprintf('    CT Status: %d | Biomass: %.6f\n', sol_temp.stat, sol_temp.f);
    end

    fprintf('\n=== APPLYING DIET ===\n');
    % Apply diet to models
    [model_PC, totalDietRxns, unmatchedCount] = setDietBoundsFromFile(Model_PC_n, dietPath);
    [model_CT, ~, ~] = setDietBoundsFromFile(Model_CT_n, dietPath);

    fprintf('Diet applied: %d total reactions, %d unmatched\n', totalDietRxns, unmatchedCount);

    fprintf('\n=== FBA AFTER APPLYING DIET ===\n');
    % Test PC model AFTER diet
    biomass_idx_PC = find(contains(model_PC.rxns, 'biomass_reaction', 'IgnoreCase', true));
    fprintf('Found %d biomass reactions in PC model after diet\n', length(biomass_idx_PC));

    % Store after diet results
    after_PC = [];
    after_CT = [];

    for j = 1:length(biomass_idx_PC)
        biomass_rxn = model_PC.rxns{biomass_idx_PC(j)};
        fprintf('  Testing biomass %d: %s\n', j, biomass_rxn);
        
        % PC model after diet
        model_temp = changeObjective(model_PC, biomass_rxn);
        sol_temp = optimizeCbModel(model_temp);
        after_PC(j) = sol_temp.f;
        fprintf('    PC Status: %d | Biomass: %.6f\n', sol_temp.stat, sol_temp.f);
        
        % CT model after diet
        model_temp = changeObjective(model_CT, biomass_rxn);
        sol_temp = optimizeCbModel(model_temp);
        after_CT(j) = sol_temp.f;
        fprintf('    CT Status: %d | Biomass: %.6f\n', sol_temp.stat, sol_temp.f);
    end

    % === DIET IMPACT COMPARISON ===
    fprintf('\n DIET IMPACT SUMMARY FOR %s:\n', upper(dietName));
    
    for j = 1:length(biomass_idx_PC)
        biomass_rxn = biomass_names{j};
        
        if ~isnan(before_PC(j)) && ~isnan(after_PC(j)) && ~isnan(before_CT(j)) && ~isnan(after_CT(j))
            change_PC = after_PC(j) - before_PC(j);
            change_CT = after_CT(j) - before_CT(j);
            
            if before_PC(j) ~= 0
                percent_change_PC = (change_PC / before_PC(j)) * 100;
            else
                percent_change_PC = 0;
            end
            
            if before_CT(j) ~= 0
                percent_change_CT = (change_CT / before_CT(j)) * 100;
            else
                percent_change_CT = 0;
            end
            
            fprintf('  %s:\n', biomass_rxn);
            fprintf('    PC: %.6f → %.6f (Δ=%.6f, %.1f%%)\n', before_PC(j), after_PC(j), change_PC, percent_change_PC);
            fprintf('    CT: %.6f → %.6f (Δ=%.6f, %.1f%%)\n', before_CT(j), after_CT(j), change_CT, percent_change_CT);
            
            % Store results in table
            results_summary = [results_summary; table({dietName}, {biomass_rxn}, ...
                before_PC(j), after_PC(j), change_PC, percent_change_PC, ...
                before_CT(j), after_CT(j), change_CT, percent_change_CT, ...
                totalDietRxns, unmatchedCount, ...
                'VariableNames', {'Diet', 'Biomass_Reaction', ...
                'PC_Before', 'PC_After', 'PC_Change', 'PC_Percent_Change', ...
                'CT_Before', 'CT_After', 'CT_Change', 'CT_Percent_Change', ...
                'Total_Diet_Rxns', 'Unmatched_Count'})];
        else
            fprintf('  %s: Infeasible in one or more conditions\n', biomass_rxn);
        end
    end
    
    % Save individual diet models
    if ~exist('./models/Diet_models', 'dir')
        mkdir('./models/Diet_models');
    end
    save(['./models/Diet_models/model_PC_' dietName '.mat'], 'model_PC');
    save(['./models/Diet_models/model_CT_' dietName '.mat'], 'model_CT');
end


% Save detailed results to CSV
writetable(results_summary, 'All_Diets_FBA_Comparison.csv');
fprintf('Results saved to: All_Diets_FBA_Comparison.csv\n');

% Display summary table
fprintf('\n=== COMPLETE DIET COMPARISON SUMMARY ===\n');
disp(results_summary);

% Generate summary statistics
if height(results_summary) > 0
    fprintf('\n=== BEST AND WORST DIET EFFECTS ACROSS ALL DIETS ===\n');
    
    % Find best and worst for PC
    [max_PC_change, best_PC_idx] = max(results_summary.PC_Percent_Change);
    [min_PC_change, worst_PC_idx] = min(results_summary.PC_Percent_Change);
    
    % Find best and worst for CT
    [max_CT_change, best_CT_idx] = max(results_summary.CT_Percent_Change);
    [min_CT_change, worst_CT_idx] = min(results_summary.CT_Percent_Change);
    
    fprintf(' Best PC improvement: %s (%s) - %.1f%% increase\n', ...
        results_summary.Diet{best_PC_idx}, results_summary.Biomass_Reaction{best_PC_idx}, max_PC_change);
    fprintf(' Worst PC effect: %s (%s) - %.1f%% change\n', ...
        results_summary.Diet{worst_PC_idx}, results_summary.Biomass_Reaction{worst_PC_idx}, min_PC_change);
    fprintf(' Best CT improvement: %s (%s) - %.1f%% increase\n', ...
        results_summary.Diet{best_CT_idx}, results_summary.Biomass_Reaction{best_CT_idx}, max_CT_change);
    fprintf(' Worst CT effect: %s (%s) - %.1f%% change\n', ...
        results_summary.Diet{worst_CT_idx}, results_summary.Biomass_Reaction{worst_CT_idx}, min_CT_change);
    
    % Diet ranking by average effect
    fprintf('\n=== DIET RANKING BY AVERAGE PC EFFECT ===\n');
    unique_diets = unique(results_summary.Diet);
    diet_avg_effects = [];
    
    for i = 1:length(unique_diets)
        diet_rows = strcmp(results_summary.Diet, unique_diets{i});
        avg_effect = mean(results_summary.PC_Percent_Change(diet_rows));
        diet_avg_effects = [diet_avg_effects; avg_effect];
        fprintf('%s: %.2f%% average change\n', unique_diets{i}, avg_effect);
    end
end
%%
function [model, totalDietRxns, unmatchedCount] = setDietBoundsFromFile(model, dietFilePath)
    tissuePrefixes = {'AD_', 'SK_', 'GN_', 'OO_', 'EN_'};
    bloodConnectedTissues = {'AD_', 'SK_', 'GN_', 'EN_'}; % OO_ excluded - only connects to GN_
    
    % Read diet file
    dietTable = readtable(dietFilePath, 'FileType', 'text', 'Delimiter', '\t', 'VariableNamingRule', 'preserve');
    totalDietRxns = height(dietTable);
    reactionNames = dietTable.Reaction;
    fluxValues = dietTable.("Flux Value");

    % Find exchange reactions
    exc_rxns = startsWith(model.rxns, 'EX_');
    exc_rxns_idx = find(exc_rxns);

    % FIRST: Set all exchange reaction lower bounds to 0 (no uptake allowed)
    model.lb(exc_rxns_idx) = 0;

    % Identify external metabolites (remove 'Bl_')
    externalMets = cell(numel(exc_rxns_idx), 1);
    for i = 1:numel(exc_rxns_idx)
        rxnIdx = exc_rxns_idx(i);
        metIdx = find(model.S(:, rxnIdx) ~= 0);
        if ~isempty(metIdx)
            metName = model.mets{metIdx(1)};
            metNameNoBl = erase(metName, 'Bl_');
            externalMets{i} = metNameNoBl;
        end
    end

    % Clean diet reaction names (remove 'EX_')
    dietMets = reactionNames;
    for i = 1:numel(dietMets)
        if startsWith(dietMets{i}, 'EX_')
            dietMets{i} = extractAfter(dietMets{i}, 3);
        end
    end

    % Set lower bounds ONLY for metabolites present in the diet
    for i = 1:numel(dietMets)
        matchIdx = find(strcmp(externalMets, dietMets{i}));
        if ~isempty(matchIdx)
            rxnIdx = exc_rxns_idx(matchIdx(1));
            model.lb(rxnIdx) = -fluxValues(i); % Allow uptake for diet metabolites
        end
    end

    % Add missing exchange reactions for unmatched diet metabolites (if blood met exists)
    unmatchedIdx = find(~ismember(dietMets, externalMets));
    for i = 1:numel(unmatchedIdx)
        metName = ['Bl_' dietMets{unmatchedIdx(i)}];
        rxnName = ['EX_Bl_' dietMets{unmatchedIdx(i)}];
        if ~ismember(metName, model.mets)
            continue;
        end
        if ~ismember(rxnName, model.rxns)
            model = addExchangeRxn(model, metName, -fluxValues(unmatchedIdx(i)), 1000);
            model.rxns{end} = rxnName;
        else
            % If exchange reaction already exists, update its lower bound
            rxnIdx = find(strcmp(model.rxns, rxnName));
            model.lb(rxnIdx) = -fluxValues(unmatchedIdx(i));
        end
    end

    % Find diet mets not in blood exchange but present in tissue external mets
    % EXCLUDE OOCYTE from blood connections
    metsInTissueNotBlood = {};
    for i = 1:numel(unmatchedIdx)
        dietMet = dietMets{unmatchedIdx(i)};
        foundInBloodConnectedTissue = false;
        
        % Only check blood-connected tissues (excludes OO_)
        for t = 1:numel(bloodConnectedTissues)
            tissueMet = [bloodConnectedTissues{t} dietMet];
            if ismember(tissueMet, model.mets)
                foundInBloodConnectedTissue = true;
                break;
            end
        end
        
        if foundInBloodConnectedTissue
            metsInTissueNotBlood{end+1} = dietMet;
        end
    end

    % Add blood metabolite if missing, transport, and exchange reactions for these mets
    % ONLY for blood-connected tissues (excludes OO_)
    for i = 1:numel(metsInTissueNotBlood)
        dietMet = metsInTissueNotBlood{i};
        bloodMet = ['Bl_' dietMet];

        % Add blood metabolite if not present
        if ~ismember(bloodMet, model.mets)
            model = addMetabolite(model, bloodMet);
        end

        % Add transport reactions ONLY for blood-connected tissues
        for t = 1:numel(bloodConnectedTissues)
            tissueMet = [bloodConnectedTissues{t} dietMet];
            transportRxn = ['T_' bloodConnectedTissues{t}(1:end-1) '_' dietMet];
            if ismember(tissueMet, model.mets) && ~ismember(transportRxn, model.rxns)
                mets = {bloodMet, tissueMet};
                stoich = [-1, 1];
                model = addReaction(model, transportRxn, ...
                    'metaboliteList', mets, ...
                    'stoichCoeffList', stoich, ...
                    'lowerBound', -1000, ...
                    'upperBound', 1000, ...
                    'reversible', true);
            end
        end

        % Add blood exchange reaction if not present, or update lower bound
        rxnName = ['EX_Bl_' dietMet];
        idxInDiet = find(strcmp(dietMets, dietMet), 1); % get index for flux value
        if ~ismember(rxnName, model.rxns)
            model = addExchangeRxn(model, bloodMet, -fluxValues(idxInDiet), 1000);
            % Rename the last added reaction properly
            model.rxns{end} = rxnName;
        else
            rxnIdx = find(strcmp(model.rxns, rxnName));
            model.lb(rxnIdx) = -fluxValues(idxInDiet);
        end
    end

    % Display diet mets not present in blood or any blood-connected tissue
    metsNotInModel = {};
    for i = 1:numel(unmatchedIdx)
        dietMet = dietMets{unmatchedIdx(i)};
        foundInBloodConnectedTissue = false;
        
        % Check only blood-connected tissues
        for t = 1:numel(bloodConnectedTissues)
            tissueMet = [bloodConnectedTissues{t} dietMet];
            if ismember(tissueMet, model.mets)
                foundInBloodConnectedTissue = true;
                break;
            end
        end
        
        bloodMet = ['Bl_' dietMet];
        if ~foundInBloodConnectedTissue && ~ismember(bloodMet, model.mets)
            metsNotInModel{end+1} = dietMet;
        end
    end

    unmatchedCount = numel(metsNotInModel);
    
    fprintf('ℹ️  Note: Oocyte (OO_) metabolites excluded from blood transport - connects only via granulosa\n');
end