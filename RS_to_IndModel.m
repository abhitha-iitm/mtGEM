function IndModels_withRS = RS_to_IndModel(IndModels,RS_module,mNames,TissInterac)
    IndModels_withRS = {};
    for i = 1:numel(IndModels)
        CurrModel = IndModels{i};
        Curr_RS_module = RS_module;
        mets_e = Curr_RS_module.mets(find(endsWith(Curr_RS_module.mets,'[e]')));
        
        CurrTissInterac = TissInterac{i};
        p = find(contains(string(TissInterac),mNames{i}));
        if ~isempty(p)
            CurrTissInterac{end+1} = mNames{p};
        end
        EX_ind = find(startsWith(Curr_RS_module.rxns,'EX_'));
        EX_rxns = Curr_RS_module.rxns(EX_ind);
        Curr_RS_module = removeRxns(Curr_RS_module, EX_rxns);

        for k = 1:numel(CurrTissInterac)
            mets_TI = strcat((repelem({[CurrTissInterac{k},'_']},numel(mets_e)))',mets_e);
            [mets_TI, sp_in] = setdiff(mets_TI,CurrModel.mets,'stable');
            Curr_RS_module = addMultipleMetabolites(Curr_RS_module, mets_TI);
            
            rxnId = strcat((repelem({'Tr'},numel(mets_TI)))',mets_TI,(repelem({['_',mNames{i},'2',CurrTissInterac{k}]},numel(mets_TI)))');
            rxnName = strcat((repelem({'Transport'},numel(mets_TI)))',mets_TI,(repelem({['_',mNames{i},'2',CurrTissInterac{k}]},numel(mets_TI)))');
            metList = [mets_e(sp_in);mets_TI];
            Stoi = [diag(repelem(-1,numel(rxnId)));diag(repelem(1,numel(rxnId)))];
            Curr_RS_module = addMultipleReactions(Curr_RS_module,rxnId,metList,Stoi,'rxnNames',rxnName);
           
            rxnId = strcat((repelem({'EX_'},numel(mets_TI)))',mets_TI);
            Stoi = diag(repelem(-1,numel(mets_TI)));
            Curr_RS_module = addMultipleReactions(Curr_RS_module,rxnId,mets_TI,Stoi,'rxnNames',rxnId);
    

        end

        
        Model_withRS = mergeTwoModels(CurrModel,Curr_RS_module);
        IndModels_withRS{end+1,1} = Model_withRS;
    end
end