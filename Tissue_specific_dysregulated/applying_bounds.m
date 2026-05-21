% filepath: c:\Users\Admin\Desktop\Project\PCOS_multitissue\mtGEM\Tissue_specific_dysregulated\applying_bounds.m
% Define tissues and conditions
tissues = {'AD', 'SK', 'GN', 'OO', 'ED'};
conditions = {'CT', 'PC'};

% Load FVA results
fva_CT = readtable('FVA_CT_noObjective.csv');
fva_PC = readtable('FVA_PC_noObjective.csv');

for i = 1:length(tissues)
    for j = 1:length(conditions)
        tissue = tissues{i};
        condition = conditions{j};
        
        % Load individual model - FIXED
        model_file = sprintf('../models/Individual_models/%s_%s.mat', tissue, condition);
        model_data = load(model_file);
        field_names = fieldnames(model_data);
        model = model_data.(field_names{1});  % Fixed: get field name first, then access
        
        % Find transport reactions (starting with 'Tr' and containing '_2')
        transport_rxns = {};
        for k = 1:length(model.rxns)
            rxn = model.rxns{k};
            if startsWith(rxn, 'Tr') && contains(rxn, '_2')
                transport_rxns{end+1} = rxn;
            end
        end
        
        % Select FVA table
        if strcmp(condition, 'CT')
            fva_table = fva_CT;
        else
            fva_table = fva_PC;
        end
        
        % Apply bounds by removing tissue prefix from FVA reactions
        bounds_applied = 0;
        for k = 1:length(transport_rxns)
            individual_rxn = transport_rxns{k}; % e.g., 'Trac[e]_2Bl'
            rxn_idx = find(strcmp(model.rxns, individual_rxn));
            
            % Find matching reaction in FVA table by removing tissue prefix
            fva_idx = [];
            for m = 1:height(fva_table)
                fva_rxn = fva_table.Reaction{m};
                
                % Remove tissue prefix from FVA reaction
                % e.g., 'Trac[e]_AD2Bl' -> 'Trac[e]_2Bl'
                fva_rxn_no_tissue = strrep(fva_rxn, ['_' tissue '2'], '_2');
                
                % Check if it matches individual model reaction
                if strcmp(fva_rxn_no_tissue, individual_rxn)
                    fva_idx = m;
                    break;
                end
            end
            
            if ~isempty(fva_idx)
                % Apply bounds
                current_lb = model.lb(rxn_idx);
                current_ub = model.ub(rxn_idx);
                
                new_lb = max(current_lb, fva_table.MinFlux(fva_idx));
                new_ub = min(current_ub, fva_table.MaxFlux(fva_idx));
                
                model.lb(rxn_idx) = new_lb;
                model.ub(rxn_idx) = new_ub;
                bounds_applied = bounds_applied + 1;
                
                fprintf('Matched %s -> %s: bounds [%.4f, %.4f]\n', ...
                    individual_rxn, fva_table.Reaction{fva_idx}, new_lb, new_ub);
            else
                fprintf('No match found for %s in %s model\n', individual_rxn, tissue);
            end
        end
        
        % Save constrained model
        output_file = sprintf('./indi_models/%s_%s_constrained.mat', tissue, condition);
        if ~exist('./indi_models', 'dir'), mkdir('./indi_models'); end
        
        save(output_file, 'model');
        fprintf('%s: Applied bounds to %d/%d transport reactions\n', ...
            output_file, bounds_applied, length(transport_rxns));
    end
end
