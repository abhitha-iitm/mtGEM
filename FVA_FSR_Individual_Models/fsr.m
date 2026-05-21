% List of tissues
tissues = {'AD','GN','OO','SK','ED'};

epsilon = 1e-6;

for t = 1:length(tissues)

    tissue = tissues{t};

    fprintf('\n============================\n');
    fprintf('Running FSR for %s\n', tissue);
    fprintf('============================\n');

    % -----------------------------
    % Load FVA results
    % -----------------------------
    fva_CT = readtable(['FVA_' tissue '_CT.csv']);
    fva_PC = readtable(['FVA_' tissue '_PC.csv']);

    % -----------------------------
    % Get common reactions
    % -----------------------------
    [common_rxns, idx_CT, idx_PC] = intersect(fva_CT.Reaction, fva_PC.Reaction, 'stable');

    fva_CT_common = fva_CT(idx_CT, :);
    fva_PC_common = fva_PC(idx_PC, :);

    % -----------------------------
    % Initialize
    % -----------------------------
    num_rxns = height(fva_CT_common);
    FSR = zeros(num_rxns, 1);

    % -----------------------------
    % Flux Span Ratio
    % -----------------------------
    for i = 1:num_rxns
        span_disease = fva_PC_common.MaxFlux(i) - fva_PC_common.MinFlux(i);
        span_control = fva_CT_common.MaxFlux(i) - fva_CT_common.MinFlux(i);
        FSR(i) = (span_disease + epsilon) / (span_control + epsilon);
    end

    % -----------------------------
    % Classification
    % -----------------------------
    is_upregulated   = FSR > 2;
    is_downregulated = FSR < 0.5;

    num_up = sum(is_upregulated);
    num_down = sum(is_downregulated);
    total_rxns = num_rxns;

    percent_up = (num_up / total_rxns) * 100;
    percent_down = (num_down / total_rxns) * 100;

    fprintf('Total reactions: %d\n', total_rxns);
    fprintf('Upregulated: %d (%.2f%%)\n', num_up, percent_up);
    fprintf('Downregulated: %d (%.2f%%)\n', num_down, percent_down);

    % -----------------------------
    % Results table
    % -----------------------------
% Keep only dysregulated reactions
is_dysregulated = is_upregulated | is_downregulated;

filtered_rxns = common_rxns(is_dysregulated);
filtered_FSR  = FSR(is_dysregulated);

Status = strings(sum(is_dysregulated),1);
Status(FSR(is_dysregulated) > 2) = "Upregulated";
Status(FSR(is_dysregulated) < 0.5) = "Downregulated";

FSR_table = table(filtered_rxns, filtered_FSR, Status, ...
    'VariableNames', {'Reaction', 'FSR', 'RegulationStatus'});

    % -----------------------------
    % Save results
    % -----------------------------
    writetable(FSR_table, ['FSR_' tissue '.csv']);

    % -----------------------------
    % Dysregulated summary
    % -----------------------------
    is_dysregulated = is_upregulated | is_downregulated;
    num_dysregulated = sum(is_dysregulated);
    percent_dysregulated = (num_dysregulated / total_rxns) * 100;

    fprintf('Dysregulated: %d (%.2f%%)\n', ...
        num_dysregulated, percent_dysregulated);

end

fprintf('\n✅ All FSR completed\n');