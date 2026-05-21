function [IndModels] = GetIndividualTissueModels(MulModel,mNames,TissInterac)
    
% no sink added model
%% FVA for transport reactions (without objective)
    Tr_rxn_ind = find(startsWith(MulModel.rxns,'Tr'));
    Tr_rxns = MulModel.rxns(Tr_rxn_ind);
    MulModel.c(:) = 0;
    tic
    [min_Tr,max_Tr] = fluxVariability(MulModel,'rxnNameList',Tr_rxns);
    toc
%% Individual models
IndModels = {};
for i = 1:numel(mNames)
    % remove other tissue reactions 
    names = {strcat(mNames{i},'_'),string(strcat(mNames{i},'2',TissInterac{i}))};
    for j = 1:numel(TissInterac)
        if strcmp(mNames(i),string(TissInterac(j)))
            names{end+1} = strcat(mNames{j},'2',mNames{i});
        end
    end
    CurrModel = removeRxns(MulModel,MulModel.rxns(find(~contains(MulModel.rxns,string(names)))));
    
    % add exchange for all transport reactions
    CurrTrRxns_Ind = find(startsWith(CurrModel.rxns,'Tr'));
    CurrTrRxns = CurrModel.rxns(CurrTrRxns_Ind);
    CurrTrMets = {};
    for k = 1:numel(CurrTrRxns_Ind)
        CurrTrMets{end+1,1} = char(CurrModel.mets(find(CurrModel.S(:,CurrTrRxns_Ind(k))==1)));
    end
    p = find(contains(string(TissInterac),mNames{i}));
    if ~isempty(p)
        CurrTrMets = strrep(CurrTrMets,mNames{i},mNames{p});
    end
    % --- Add missing metabolites to avoid error ---
for m = 1:numel(CurrTrMets)
    metName = CurrTrMets{m};
    if ~ismember(metName, CurrModel.mets)
        CurrModel = addMetabolite(CurrModel, metName);
    end
end

    % --- Create exchange reactions for transport metabolites ---
    CurrTrMets = CurrTrMets(:);
rxnId = strcat((repelem({'EX_'}, numel(CurrTrMets)))', CurrTrMets);

% Remove duplicate metabolites (important to avoid errors)
[CurrTrMetsUnique, ia] = unique(CurrTrMets, 'stable');
rxnIdUnique = rxnId(ia);
StoiUnique = diag(repelem(-1, numel(CurrTrMetsUnique)));

CurrModel = addMultipleReactions( ...
    CurrModel, ...
    rxnIdUnique, ...
    string(CurrTrMetsUnique), ...
    StoiUnique, ...
    'rxnNames', rxnIdUnique ...
);

    %ind_start = find(startsWith(CurrModel.genes,mNames{i}));
    %CurrModel.rxnGeneMat = CurrModel.rxnGeneMat(:,ind_start:ind_start+2247);

    % add FVA constraints for transport reactions
    for k = 1:numel(CurrTrRxns)
        ind = find(contains(Tr_rxns,CurrTrRxns(k)));
        CurrModel.lb(CurrTrRxns_Ind(k)) = min_Tr(ind);
        CurrModel.ub(CurrTrRxns_Ind(k)) = max_Tr(ind);
    end
    %CurrModel.genes = CurrModel.genes(startsWith(CurrModel.genes,mNames{i}));
    %CurrModel.geneNames = CurrModel.geneNames(startsWith(CurrModel.genes,mNames{i}));
    %CurrModel.geneSymbol = CurrModel.geneSymbol(startsWith(CurrModel.genes,mNames{i}));
    
    % removing tissue names
    CurrModel.mets(startsWith(CurrModel.mets,strcat(mNames{i},'_'))) = extractAfter(CurrModel.mets(startsWith(CurrModel.mets,strcat(mNames{i},'_'))),strcat(mNames{i},'_'));
    CurrModel.rxns(startsWith(CurrModel.rxns,strcat(mNames{i},'_'))) = extractAfter(CurrModel.rxns(startsWith(CurrModel.rxns,strcat(mNames{i},'_'))),strcat(mNames{i},'_'));
    %CurrModel.genes(startsWith(CurrModel.genes,strcat(mNames{i},'_'))) = extractAfter(CurrModel.genes(startsWith(CurrModel.genes,strcat(mNames{i},'_'))),strcat(mNames{i},'_'));
    
    for j = 1:numel(TissInterac{i})
        CurrModel.rxns(contains(CurrModel.rxns,strcat(mNames{i},'2',TissInterac{i}{j}))) = strrep(CurrModel.rxns(contains(CurrModel.rxns,strcat(mNames{i},'2',TissInterac{i}{j}))),strcat(mNames{i},'2',TissInterac{i}{j}),strcat('2',TissInterac{i}{j}));
    end
    
    IndModels{end+1,1} = CurrModel;
end


end
