FSR_results = readtable('FSR_results_newlogic_newModel.csv');

tissues = {'AD', 'SK', 'GN', 'OO', 'EN'};

for i = 1:length(tissues)
    tissue = tissues{i};
    
    % Getting current tissue dysregulated reactions
    tissue_pattern = sprintf('%s_', tissue)
    current_tissue_mask = contains(FSR_results.Reaction, tissue_pattern, 'IgnoreCase', true);
    current_tissue_dys = FSR_results(current_tissue_mask & ~strcmp(FSR_results.RegulationStatus, 'Unchanged'), :);
    fprintf('Current tissue (%s) dysregulated reactions:\n', tissue);
    disp(current_tissue_dys.Reaction);
    
    % Getting all other tissues dysregulated reactions (base names only)
    other_tissues_dys_base = {};
    for j = 1:length(tissues)
        if ~strcmp(tissues{j}, tissue)  % Only process OTHER tissues, not current tissue
            other_pattern = sprintf('%s_', tissues{j});
            other_mask = contains(FSR_results.Reaction, other_pattern, 'IgnoreCase', true);
            other_dys = FSR_results(other_mask & ~strcmp(FSR_results.RegulationStatus, 'Unchanged'), :);
            
            fprintf('Other tissue (%s) dysregulated reactions:\n', tissues{j});
            disp(other_dys.Reaction);
            
            % Extract base reaction names (without tissue prefix)
            for k = 1:height(other_dys)
                base_name = extractAfter(other_dys.Reaction{k}, tissues{j} + "_");
                other_tissues_dys_base{end+1} = base_name;
                fprintf('Extracted base name from %s: %s\n', other_dys.Reaction{k}, base_name);
            end
        end
    end
    
    % Finding tissue-specific reactions
    tissue_specific = table();
    for k = 1:height(current_tissue_dys)
        current_base = extractAfter(current_tissue_dys.Reaction{k}, tissue + "_");
        
        % Check if this base reaction is NOT dysregulated in other tissues
        if ~ismember(current_base, other_tissues_dys_base)
            tissue_specific = [tissue_specific; current_tissue_dys(k, :)];
        end
    end
    

    if height(tissue_specific) > 0
        fprintf('Found %d %s-specific dysregulated reactions:\n', height(tissue_specific), tissue);
        
        % Add regulation direction column
        tissue_specific.Direction = tissue_specific.RegulationStatus;
        
        % Save simple CSV with reaction and direction
        output_table = table(tissue_specific.Reaction, tissue_specific.Direction, ...
            'VariableNames', {'Reaction', 'Regulation_Direction'});
        
        filename = sprintf('FSR_%s_specific_dysregulated.csv', tissue);
        writetable(output_table, filename);
        
        % Display summary
        up_count = sum(strcmp(tissue_specific.Direction, 'Upregulated'));
        down_count = sum(strcmp(tissue_specific.Direction, 'Downregulated'));
        
        fprintf('  Upregulated: %d\n', up_count);
        fprintf('  Downregulated: %d\n', down_count);
        fprintf('  Saved to: %s\n', filename);
        
    else
        fprintf('No %s-specific dysregulated reactions found.\n', tissue);
    end
end
