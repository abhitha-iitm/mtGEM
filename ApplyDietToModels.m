diets = {'glutenFree','vegetarian', 'highfiber','mediterranean','type2diabetes','unhealthy','vegan','highprotein'};

% Create directory for diet models if it doesn't exist
if ~exist('./models/Diet_models', 'dir')
    mkdir('./models/Diet_models');
end

% Initialize results table for FBA comparison
fba_results = table();

%%
for i = 1:numel(diets)
    dietName = diets{i};
    dietPath = ['../data/' dietName '.tsv'];
    load('./models/Old_models/CT_n.mat');
    load('./models/Old_models/PC_n.mat');

    fprintf('\n========== PROCESSING %s DIET ==========\n', upper(dietName));
    
    % === FBA BEFORE DIET ===
    fprintf('\n🔵 FBA BEFORE DIET APPLICATION:\n');
    
    % Find biomass reactions
    biomass_idx_PC = find(contains(Model_PC_n.rxns, 'biomass', 'IgnoreCase', true));
    biomass_idx_CT = find(contains(Model_CT_n.rxns, 'biomass', 'IgnoreCase', true));
    
    fprintf('Found %d biomass reactions in models\n', length(biomass_idx_PC));
    
    % Store before diet results
    before_PC = [];
    before_CT = [];
    biomass_names = {};
    
    for j = 1:length(biomass_idx_PC)
        biomass_rxn = Model_PC_n.rxns{biomass_idx_PC(j)};
        biomass_names{j} = biomass_rxn;
        
        % PC model before diet
        model_temp_PC = changeObjective(Model_PC_n, biomass_rxn);
        sol_PC_before = optimizeCbModel(model_temp_PC);
        
        % CT model before diet
        model_temp_CT = changeObjective(Model_CT_n, biomass_rxn);
        sol_CT_before = optimizeCbModel(model_temp_CT);
        
        before_PC(j) = sol_PC_before.f;
        before_CT(j) = sol_CT_before.f;
        
        fprintf('  %s:\n', biomass_rxn);
        fprintf('    PC: Status=%d, Biomass=%.6f\n', sol_PC_before.stat, sol_PC_before.f);
        fprintf('    CT: Status=%d, Biomass=%.6f\n', sol_CT_before.stat, sol_CT_before.f);
        if sol_PC_before.stat == 1 && sol_CT_before.stat == 1
            fprintf('    Difference (PC-CT): %.6f\n', sol_PC_before.f - sol_CT_before.f);
        end
    end

    % === APPLY DIET ===
    fprintf('\n⚙️ APPLYING DIET CONSTRAINTS...\n');
    [model_PC, totalDietRxns, unmatchedCount] = setDietBoundsFromFile(Model_PC_n, dietPath);
    [model_CT, ~, ~] = setDietBoundsFromFile(Model_CT_n, dietPath);

    save(['./models/Diet_models/model_PC_' dietName '.mat'], 'model_PC');
    save(['./models/Diet_models/model_CT_' dietName '.mat'], 'model_CT');

    fprintf('Diet: %s | Total reactions in diet: %d | Reactions without flux addition: %d\n', ...
        dietName, totalDietRxns, unmatchedCount);

    % === FBA AFTER DIET ===
    fprintf('\n🟠 FBA AFTER DIET APPLICATION:\n');
    
    % Store after diet results
    after_PC = [];
    after_CT = [];
    
    for j = 1:length(biomass_idx_PC)
        biomass_rxn = model_PC.rxns{biomass_idx_PC(j)};
        
        % PC model after diet
        model_temp_PC = changeObjective(model_PC, biomass_rxn);
        sol_PC_after = optimizeCbModel(model_temp_PC);
        
        % CT model after diet
        model_temp_CT = changeObjective(model_CT, biomass_rxn);
        sol_CT_after = optimizeCbModel(model_temp_CT);
        
        after_PC(j) = sol_PC_after.f;
        after_CT(j) = sol_CT_after.f;
        
        fprintf('  %s:\n', biomass_rxn);
        fprintf('    PC: Status=%d, Biomass=%.6f\n', sol_PC_after.stat, sol_PC_after.f);
        fprintf('    CT: Status=%d, Biomass=%.6f\n', sol_CT_after.stat, sol_CT_after.f);
        if sol_PC_after.stat == 1 && sol_CT_after.stat == 1
            fprintf('    Difference (PC-CT): %.6f\n', sol_PC_after.f - sol_CT_after.f);
        end
    end
    
    % === DIET IMPACT COMPARISON ===
    fprintf('\n📊 DIET IMPACT SUMMARY:\n');
    
    for j = 1:length(biomass_idx_PC)
        biomass_rxn = biomass_names{j};
        
        if ~isnan(before_PC(j)) && ~isnan(after_PC(j)) && ~isnan(before_CT(j)) && ~isnan(after_CT(j))
            change_PC = after_PC(j) - before_PC(j);
            change_CT = after_CT(j) - before_CT(j);
            percent_change_PC = (change_PC / before_PC(j)) * 100;
            percent_change_CT = (change_CT / before_CT(j)) * 100;
            
            fprintf('  %s:\n', biomass_rxn);
            fprintf('    PC: %.6f → %.6f (Δ=%.6f, %.1f%%)\n', before_PC(j), after_PC(j), change_PC, percent_change_PC);
            fprintf('    CT: %.6f → %.6f (Δ=%.6f, %.1f%%)\n', before_CT(j), after_CT(j), change_CT, percent_change_CT);
            
            % Store results in table
            fba_results = [fba_results; table({dietName}, {biomass_rxn}, ...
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
    
    fprintf('\n========== END %s ANALYSIS ==========\n', upper(dietName));
end

% === SAVE RESULTS AND SUMMARY ===
fprintf('\n\n ALL DIETS PROCESSED! GENERATING SUMMARY...\n');

% Save detailed results to CSV
writetable(fba_results, 'FBA_Diet_Comparison_Detailed.csv');
fprintf(' Detailed results saved to: FBA_Diet_Comparison_Detailed.csv\n');

% Display summary table
fprintf('\n=== FBA DIET COMPARISON SUMMARY ===\n');
disp(fba_results);

% Generate summary statistics
if height(fba_results) > 0
    fprintf('\n=== BEST AND WORST DIET EFFECTS ===\n');
    
    % Find best and worst for PC
    [~, best_PC_idx] = max(fba_results.PC_Percent_Change);
    [~, worst_PC_idx] = min(fba_results.PC_Percent_Change);
    
    % Find best and worst for CT
    [~, best_CT_idx] = max(fba_results.CT_Percent_Change);
    [~, worst_CT_idx] = min(fba_results.CT_Percent_Change);
    
    fprintf(' Best PC improvement: %s (%s) - %.1f%% increase\n', ...
        fba_results.Diet{best_PC_idx}, fba_results.Biomass_Reaction{best_PC_idx}, fba_results.PC_Percent_Change(best_PC_idx));
    fprintf(' Worst PC effect: %s (%s) - %.1f%% change\n', ...
        fba_results.Diet{worst_PC_idx}, fba_results.Biomass_Reaction{worst_PC_idx}, fba_results.PC_Percent_Change(worst_PC_idx));
    fprintf(' Best CT improvement: %s (%s) - %.1f%% increase\n', ...
        fba_results.Diet{best_CT_idx}, fba_results.Biomass_Reaction{best_CT_idx}, fba_results.CT_Percent_Change(best_CT_idx));
    fprintf(' Worst CT effect: %s (%s) - %.1f%% change\n', ...
        fba_results.Diet{worst_CT_idx}, fba_results.Biomass_Reaction{worst_CT_idx}, fba_results.CT_Percent_Change(worst_CT_idx));
end

%%
function [model, totalDietRxns, unmatchedCount] = setDietBoundsFromFile(model, dietFilePath)
tissuePrefixes = {'AD_', 'SK_', 'GN_', 'OO_', 'EN_'};
% Read diet file
dietTable = readtable(dietFilePath, 'FileType', 'text', 'Delimiter', '\t', 'VariableNamingRule', 'preserve');
totalDietRxns = height(dietTable);
reactionNames = dietTable.Reaction;
fluxValues = dietTable.("Flux Value");

% Find exchange reactions
exc_rxns = startsWith(model.rxns, 'EX_');
exc_rxns_idx = find(exc_rxns);

% Identify external metabolites (remove 'Bl_')
externalMets = cell(numel(exc_rxns_idx),1);
for i = 1:numel(exc_rxns_idx)
    rxnIdx = exc_rxns_idx(i);
    metIdx = find(model.S(:, rxnIdx) ~= 0);
    metName = model.mets{metIdx};
    metNameNoBl = erase(metName, 'Bl_');
    externalMets{i} = metNameNoBl;
end

% Clean diet reaction names (remove 'EX_')
dietMets = reactionNames;
for i = 1:numel(dietMets)
    if startsWith(dietMets{i}, 'EX_')
        dietMets{i} = extractAfter(dietMets{i}, 3);
    end
end

% Set lower bounds if metabolite exists
for i = 1:numel(dietMets)
    matchIdx = find(strcmp(externalMets, dietMets{i}));
    if ~isempty(matchIdx)
        rxnIdx = exc_rxns_idx(matchIdx);
        model.lb(rxnIdx) = fluxValues(i);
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
        model = addExchangeRxn(model, metName, fluxValues(unmatchedIdx(i)), 1000);
        model.rxns{end} = rxnName;
    end
end

% Find diet mets not in blood exchange but present in tissue external mets
metsInTissueNotBlood = {};
for i = 1:numel(unmatchedIdx)
    dietMet = dietMets{unmatchedIdx(i)};
    foundInTissue = false;
    for t = 1:numel(tissuePrefixes)
        tissueMet = [tissuePrefixes{t} dietMet];
        if ismember(tissueMet, model.mets)
            foundInTissue = true;
            break;
        end
    end
    if foundInTissue
        metsInTissueNotBlood{end+1} = dietMet;
    end
end


% Display diet mets not present in blood or any tissue
metsNotInModel = {};
for i = 1:numel(unmatchedIdx)
    dietMet = dietMets{unmatchedIdx(i)};
    foundInTissue = false;
    for t = 1:numel(tissuePrefixes)
        tissueMet = [tissuePrefixes{t} dietMet];
        if ismember(tissueMet, model.mets)
            foundInTissue = true;
            break;
        end
    end
    bloodMet = ['Bl_' dietMet];
    if ~foundInTissue && ~ismember(bloodMet, model.mets)
        metsNotInModel{end+1} = dietMet;
    end
end

unmatchedCount = numel(metsNotInModel);
end