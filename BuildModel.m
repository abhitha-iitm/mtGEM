%% Sink mets
% sink = cellstr(setdiff(BloodMetCons.exc_mets,bloodmets));
% sinkMets_y ={{},{},{},sink,{}}; % OO-compartment also
sinkMets_n = {}; % OO-GN only
mNames={'AD','SK','GN','OO','ED'}';
TissInterac={{'Bl'},{'Bl'},{'Bl'},{'GN'},{'Bl'}}';
load('../data/Reconmodel.mat')
load('./Artifacts/BloodMetConsAndCores')
load('../data/RSmodel_Recon3D1_loopless')
tol = 1e-4;
%%
Model_CT_n = load('models/Old_models/CT_n.mat'); Model_CT_n = Model_CT_n.Model_CT_n;
Model_PC_n = load('models/Old_models/PC_n.mat'); Model_PC_n = Model_PC_n.Model_PC_n;

%%
[~,~,incons_rxnName_CT] = do_consistency_checks(Model_CT_n);
[~,~,incons_rxnName_PC] = do_consistency_checks(Model_PC_n);
%% get individual models

[IndModels_CT] = GetIndividualTissueModels(Model_CT_n,mNames,TissInterac);
[IndModels_PC] = GetIndividualTissueModels(Model_PC_n,mNames,TissInterac);


AD_CT = IndModels_CT{1,1};
SK_CT = IndModels_CT{2,1};
GN_CT = IndModels_CT{3,1}; 
OO_CT = IndModels_CT{4,1};
EN_CT = IndModels_CT{5,1};

AD_PC = IndModels_PC{1,1};
SK_PC = IndModels_PC{2,1};
GN_PC = IndModels_PC{3,1};
OO_PC = IndModels_PC{4,1};
EN_PC = IndModels_PC{5,1};

% Path to save models
outputFolder = './models/Individual_models/';

% Save CT models
save(fullfile(outputFolder, 'AD_CT.mat'), 'AD_CT');
save(fullfile(outputFolder, 'SK_CT.mat'), 'SK_CT');
save(fullfile(outputFolder, 'GN_CT.mat'), 'GN_CT');
save(fullfile(outputFolder, 'OO_CT.mat'), 'OO_CT');
save(fullfile(outputFolder, 'EN_CT.mat'), 'EN_CT');

% Save PC_RS models
save(fullfile(outputFolder, 'AD_PC.mat'), 'AD_PC');
save(fullfile(outputFolder, 'SK_PC.mat'), 'SK_PC');
save(fullfile(outputFolder, 'GN_PC.mat'), 'GN_PC');
save(fullfile(outputFolder, 'OO_PC.mat'), 'OO_PC');
save(fullfile(outputFolder, 'EN_PC.mat'), 'EN_PC');


%% 
function [biomass,flux] = do_biomass_flux(Model,coreRxn_Name)
    ind_core = find(contains(Model.rxns,coreRxn_Name));
    flux = [];
    biomass = {};
    for i=1:numel(ind_core)
        biomass{end+1,1} = Model.rxns{ind_core(i)};
        Model.c(:) = 0;
        Model.c(ind_core(i)) = 1;
        sol = optimizeCbModel(Model);
        flux(end+1,1) = sol.f;
        if sol.f==0
            fprintf('%s carries zero flux.\n', biomass{i})
        end
    end

end
%%
function [cons_rxnID_fcc,cons_rxnID_spcc,incons_rxnName] = do_consistency_checks(Model)
    [cons_rxnID_fcc,~,~] = fastcc(Model);
    cons_rxnID_spcc = sprintcc(Model); 
    diff = setdiff(cons_rxnID_fcc,cons_rxnID_spcc);
    if isempty(diff)
        incons_rxnName = Model.rxnNames(setdiff(linspace(1,numel(Model.rxns),numel(Model.rxns)),cons_rxnID_spcc));
    else
        incons_rxnName = [];
    end
end
