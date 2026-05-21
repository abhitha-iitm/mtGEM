% ==============================
% FILES FROM FVA STEP
% ==============================
common_files = {
    'FVA_common_set1.csv', ...
    'FVA_common_set2.csv', ...
    'FVA_common_set3.csv', ...
    'FVA_common_set4.csv'
};

setNames = {'set1', 'set2', 'set3', 'set4'};

% ==============================
% LOOP OVER SETS
% ==============================
for k = 1:4

    fprintf('\n===========================\n');
    fprintf('Running FSR for Set %d\n', k);
    fprintf('===========================\n');

    %% ===== LOAD DATA =====
    fva = readtable(common_files{k});

    commonrxns = fva.Reaction;

    minFlux_normal  = fva.CT_Min;
    maxFlux_normal  = fva.CT_Max;

    minFlux_disease = fva.PC_Min;
    maxFlux_disease = fva.PC_Max;

    %% ===== FSR CALCULATION (YOUR LOGIC) =====
    fluxspanratio = zeros(length(commonrxns),1);

    for i = 1:length(commonrxns)

        if maxFlux_disease(i) ~= maxFlux_normal(i) && ...
                minFlux_disease(i) <= minFlux_normal(i)

            denom = (maxFlux_normal(i) - minFlux_normal(i));

            if denom ~= 0
                fluxspanratio(i) = ...
                    (maxFlux_disease(i) - minFlux_disease(i)) / denom;
            else
                fluxspanratio(i) = 0;
            end

        elseif maxFlux_disease(i) == maxFlux_normal(i) && ...
                minFlux_disease(i) == minFlux_normal(i)

            fluxspanratio(i) = 0;
        end
    end

    %% ===== CLASSIFICATION (YOUR LOGIC + >= <=) =====
    Status = repmat("Unchanged", length(commonrxns), 1);

    up_mask = (fluxspanratio ~= 0 & isfinite(fluxspanratio) & ...
        ~isnan(fluxspanratio) & fluxspanratio >= 2 & ...
        fluxspanratio < 20000);

    down_mask = (fluxspanratio ~= 0 & isfinite(fluxspanratio) & ...
        ~isnan(fluxspanratio) & fluxspanratio <= 0.5 & ...
        fluxspanratio >= 0.01);

    Status(up_mask) = "Upregulated";
    Status(down_mask) = "Downregulated";

    %% ===== ADD FSR + STATUS TO TABLE =====
    fva.FSR = fluxspanratio;
    fva.RegulationStatus = Status;

    %% ===== SAVE =====
    writetable(fva, sprintf('FSR_results_%s.csv', setNames{k}));

    %% ===== SUMMARY =====
    total_rxns = length(commonrxns);
    num_up = sum(up_mask);
    num_down = sum(down_mask);
    num_dys = sum(up_mask | down_mask);

    fprintf('Total reactions: %d\n', total_rxns);
    fprintf('Upregulated (>=2): %d\n', num_up);
    fprintf('Downregulated (<=0.5): %d\n', num_down);
    fprintf('Dysregulated: %d (%.2f%%)\n', ...
        num_dys, (num_dys/total_rxns)*100);

end