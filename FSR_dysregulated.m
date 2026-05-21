% Load FVA results
fva_CT = readtable('FVA_CT_noObjective.csv');
fva_PC = readtable('FVA_PC_noObjective.csv');

% Get common reactions
[common_rxns, idx_CT, idx_PC] = intersect(fva_CT.Reaction, fva_PC.Reaction, 'stable');
fva_CT_common = fva_CT(idx_CT, :);
fva_PC_common = fva_PC(idx_PC, :);

% Initialize
num_rxns = height(fva_CT_common);
FSR = zeros(num_rxns, 1);
epsilon = 1e-6;

% Flux Span Ratio
for i = 1:num_rxns
    span_disease = fva_PC_common.MaxFlux(i) - fva_PC_common.MinFlux(i);
    span_control = fva_CT_common.MaxFlux(i) - fva_CT_common.MinFlux(i);
    FSR(i) = (span_disease + epsilon) / (span_control + epsilon);
end

% Classify reactions
is_upregulated   = FSR > 2;
is_downregulated = FSR < 0.5;

% Count
num_up = sum(is_upregulated);
num_down = sum(is_downregulated);
total_rxns = num_rxns;

% Percent
percent_up = (num_up / total_rxns) * 100;
percent_down = (num_down / total_rxns) * 100;

fprintf('Total common reactions: %d\n', total_rxns);
fprintf('Upregulated (FSR > 2): %d (%.2f%%)\n', num_up, percent_up);
fprintf('Downregulated (FSR < 0.5): %d (%.2f%%)\n', num_down, percent_down);

% Cresults table
Status = repmat("Unchanged", num_rxns, 1);
Status(is_upregulated) = "Upregulated";
Status(is_downregulated) = "Downregulated";

FSR_table = table(common_rxns, FSR, Status, ...
    'VariableNames', {'Reaction', 'FSR', 'RegulationStatus'});

writetable(FSR_table, 'FSR_results.csv');
is_dysregulated = is_upregulated | is_downregulated;
num_dysregulated = sum(is_dysregulated);
percent_dysregulated = (num_dysregulated / total_rxns) * 100;
fprintf('Dysregulated reactions: %d (%.2f%%)\n', ...
        num_dysregulated, percent_dysregulated);
