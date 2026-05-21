
fva_CT = readtable('FVA-results-with-bm-CT.csv');
fva_PC = readtable('FVA-results-with-bm-PC.csv');

% common reactions
[common_rxns, idx_CT, idx_PC] = intersect(fva_CT.Reaction, fva_PC.Reaction, 'stable');
fva_CT_common = fva_CT(idx_CT, :);
fva_PC_common = fva_PC(idx_PC, :);

commonrxns = common_rxns;
maxFlux_normal_met = fva_CT_common.MaxFlux;      % CT = normal
minFlux_normal_met = fva_CT_common.MinFlux;
maxFlux_diseased_met = fva_PC_common.MaxFlux;    % PC = diseased
minFlux_diseased_met = fva_PC_common.MinFlux;

fluxspanrationew0=[];
for i = 1:length(commonrxns)
    %if maxFlux_diseased_met(i) > minFlux_diseased_met(i) && maxFlux_normal_met(i) > minFlux_normal_met(i); 
     if maxFlux_diseased_met(i) ~= maxFlux_normal_met(i) && minFlux_diseased_met(i) <= minFlux_normal_met(i);
        fluxspanrationew0(i)=(maxFlux_diseased_met(i) - minFlux_diseased_met(i))./(maxFlux_normal_met(i) - minFlux_normal_met(i));
     elseif maxFlux_diseased_met(i) == maxFlux_normal_met(i) && minFlux_diseased_met(i) == minFlux_normal_met(i);
        fluxspanrationew0(i)=0;
    %else fluxspanrationew0(i)=(maxFlux_diseased(i) - minFlux_diseased(i))./maxFlux_normal(i);
    end
end
fluxspanrationew=[fluxspanrationew0]';

%% reactions
Downregulated_disease =commonrxns(find((fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew<=0.5 & fluxspanrationew>=0.01)));
Upregulated_disease = commonrxns(fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew>=2 & fluxspanrationew<20000.0);

%% fsr values
fsr_Downregulated_disease=fluxspanrationew(find((fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew<=0.5 & fluxspanrationew>=0.01)));
fsr_Upregulated_disease=fluxspanrationew(find((fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew>=2& fluxspanrationew<20000.0)));

% Count
num_up = length(Upregulated_disease);
num_down = length(Downregulated_disease);
total_rxns = length(commonrxns);

% Percent
percent_up = (num_up / total_rxns) * 100;
percent_down = (num_down / total_rxns) * 100;

fprintf('Total common reactions: %d\n', total_rxns);
fprintf('Upregulated (FSR >= 2): %d (%.2f%%)\n', num_up, percent_up);
fprintf('Downregulated (0.01 <= FSR <= 0.5): %d (%.2f%%)\n', num_down, percent_down);

% Create results table using your logic
Status = repmat("Unchanged", total_rxns, 1);
up_mask = (fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew>=2 & fluxspanrationew<20000.0);
down_mask = (fluxspanrationew~=0 & isfinite(fluxspanrationew) & ~isnan(fluxspanrationew) & fluxspanrationew<=0.5 & fluxspanrationew>=0.01);

Status(up_mask) = "Upregulated";
Status(down_mask) = "Downregulated";

FSR_table = table(commonrxns, fluxspanrationew, Status, ...
    'VariableNames', {'Reaction', 'FSR', 'RegulationStatus'});

writetable(FSR_table, 'FSR_results_newlogic_newModel.csv');

num_dysregulated = num_up + num_down;
percent_dysregulated = (num_dysregulated / total_rxns) * 100;
fprintf('Dysregulated reactions: %d (%.2f%%)\n', ...
        num_dysregulated, percent_dysregulated);


dysregulated_mask = (Status ~= "Unchanged");
FSR_dysregulated = FSR_table(dysregulated_mask, :);

writetable(FSR_dysregulated, 'FSR_Dysregulated_Only.csv');

fprintf('\nDysregulated reactions: %d (%.2f%%)\n', ...
        height(FSR_dysregulated), (height(FSR_dysregulated)/total_rxns)*100);

fprintf('Saved full results to: FSR_results_newlogic_newModel.csv\n');
fprintf('Saved dysregulated-only results to: FSR_Dysregulated_Only.csv\n');

FSR_all = FSR_table;  

writetable(FSR_all, 'FSR_All_Reactions.csv');

fprintf('\nTotal reactions saved: %d\n', height(FSR_all));
fprintf('Saved all reactions (with FSR and regulation status) to: FSR_All_Reactions.csv\n');