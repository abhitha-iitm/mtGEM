% this code building multi tissue model for both pcod and normal condition
% It builds two sets of models: LP and MILP based
clear
changeCobraSolverParams('LP', 'optTol', 1e-9);
changeCobraSolverParams('LP', 'feasTol', 1e-9);
sinkMets_n = {}; % adding no sink reactions to any of the tissue
tissues_names={'AD','SK','GN','OO','EN'}'; % names of the tissues
TissInterac={{'Bl'},{'Bl'},{'Bl'},{'GN'},{'Bl'}}'; % interacting tissues
load('../data/Reconmodel.mat') % the GEM
load('./Artifacts/BloodMetConsAndCores') % core reactions and the blood metabolomics constraints
tol = 1e-6;
load('./Artifacts/all_core_rxns_CT.mat')
load('./Artifacts/all_core_rxns_PC.mat')
load('./models/Old_models/CT_n.mat')
load('./models/Old_models/PC_n.mat')
load('./models/Old_models/CT_n.mat', 'BlockedCoreRxns_CT_n');
load('./models/Old_models/PC_n.mat', 'BlockedCoreRxns_PC_n');
load('./models/Old_models/CT_n.mat')
load('./models/Old_models/PC_n.mat')
[Model_CT_LP,BlockedCoreRxns_CT_LP] = BuildMultiTissueModel(Recon3DModel,cores_CT,tissues_names,TissInterac,BloodMetCons_CT,sinkMets_n,tol,'LP');
[Model_PC_LP,BlockedCoreRxns_PC_LP] = BuildMultiTissueModel(Recon3DModel,cores_PC,tissues_names,TissInterac,BloodMetCons_PC,sinkMets_n,tol,'LP');

%%
blocked_not_in_core_CT = setdiff(BlockedCoreRxns_CT_n, all_core_rxns_CT);
blocked_not_in_core_PC = setdiff(BlockedCoreRxns_PC_n, all_core_rxns_PC);

%%
core_rxns_Model_in_CT_n = intersect(all_core_rxns_CT, Model_CT_n.rxns);
core_rxns_Model_in_PC_n = intersect(all_core_rxns_PC, Model_PC_n.rxns);
save('./Artifacts/core_rxns_Model_in_CT_n.mat', 'core_rxns_Model_in_CT_n');
save('./Artifacts/core_rxns_Model_in_PC_n.mat', 'core_rxns_Model_in_PC_n');


%% gettig the LP models
%[Model_CT_LP,BlockedCoreRxns_CT_LP] = BuildMultiTissueModel(Recon3DModel,cores_CT,tissues_names,TissInterac,BloodMetCons_CT,sinkMets_n,tol,'LP');
%[Model_PC_LP,BlockedCoreRxns_PC_LP] = BuildMultiTissueModel(Recon3DModel,cores_PC,tissues_names,TissInterac,BloodMetCons_PC,sinkMets_n,tol,'LP');
save('./models/Model_CT_LP','Model_CT_LP')
save('./models/Model_PC_LP','Model_PC_LP')
save('./Artifacts/Results_BuildMultiTissueModels_PCOD_Normal')

%%
core_rxns_in_Model_CT_LP = intersect(all_core_rxns_CT, Model_CT_LP.rxns);
core_rxns_in_Model_PC_LP = intersect(all_core_rxns_PC, Model_PC_LP.rxns);
save('./Artifacts/core_rxns_in_Model_CT_LP.mat', 'core_rxns_in_Model_CT_LP');
save('./Artifacts/core_rxns_in_Model_PC_LP.mat', 'core_rxns_in_Model_PC_LP');

%% consistency checks
a_ct_lp = sprintcc(Model_CT_LP,tol);
a_pc_lp = sprintcc(Model_PC_LP,tol);