% filepath: c:\Users\Admin\Desktop\Project\PCOS_multitissue\mtGEM\FVA_objective.m
tissues = {'AD', 'SK', 'GN', 'OO', 'EN'};
conditions = {'CT', 'PC'};

% Loop through each tissue and condition
for i = 1:length(tissues)
    for j = 1:length(conditions)
        tissue = tissues{i};
        condition = conditions{j};
        
        % Load the individual model
        model_file = sprintf('models/Individual_models/%s_%s.mat', tissue, condition);
    
        model_data = load(model_file);
        % Extract the model (adjust field name if needed)
        model_fields = fieldnames(model_data);
        model = model_data.(model_fields{1}); % Use first field
        
        % Check and set objective function if not present
        if sum(model.c) == 0
            fprintf('No objective function set for %s_%s. Setting biomass reaction...\n', tissue, condition);
            % Find biomass reaction
            biomass_idx = find(contains(model.rxns, 'biomass', 'IgnoreCase', true));
            if ~isempty(biomass_idx)
                model.c(biomass_idx(1)) = 1;
                fprintf('Set objective to: %s\n', model.rxns{biomass_idx(1)});
            else
                fprintf('No biomass reaction found. Skipping %s_%s\n', tissue, condition);
                continue;
            end
        end
        
        % First, run FBA to get optimal objective value
        fprintf('Running FBA on %s_%s model...\n', tissue, condition);
        FBA_result = optimizeCbModel(model, 'max');
        fprintf('%s_%s optimal objective: %.4f\n', tissue, condition, FBA_result.f);

        % Check if FBA was successful
        if FBA_result.stat == 1 && FBA_result.f > 0
            % Set the FBA result as lower bound for objective function
            obj_rxn_idx = find(model.c);
            model.lb(obj_rxn_idx) = FBA_result.f;
            
            % Run FVA with the constrained model
            fprintf('Running FVA on %s_%s model with objective constraint...\n', tissue, condition);
            [minFlux, maxFlux] = fluxVariability(model, 100, 'max', model.rxns);
            
            % Convert to table and save
            fva_table = table(model.rxns, minFlux, maxFlux, ...
                'VariableNames', {'Reaction', 'MinFlux', 'MaxFlux'});
            
            output_file = sprintf('FVA_%s_%s_withObjective.csv', tissue, condition);
            writetable(fva_table, output_file);
            
            fprintf('✅ FVA completed for %s_%s and saved to %s\n', tissue, condition, output_file);
        else
            fprintf('❌ FBA failed for %s_%s (Status: %d, Objective: %.4f)\n', tissue, condition, FBA_result.stat, FBA_result.f);
        end
        
    end
end

fprintf('✅ All individual model FVA analyses completed.\n');