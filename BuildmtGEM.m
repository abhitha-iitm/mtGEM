% clear
 %initCobraToolbox(false)
% changeCobraSolver ('gurobi', 'all', 1);

% get bloodmets
load('../data/Reconmodel.mat')
load('../data/RSmodel_Recon3D1_loopless.mat')
Pubchem_HMDB = readtable('../data/Blood_met.xlsx','Sheet','Pubchem_HMDB');
HMDB_HMDB_ID = readtable('../data/Blood_met.xlsx','Sheet','HMDB_HMDBID');
KEGG_HMDBID = readtable('../data/Blood_met.xlsx','Sheet','KEGG_HMDB');
Bloodmet_full = readtable('../data/Blood_met.xlsx','Sheet','Bloodmet_full');
load('./Artifacts/MultiData_sorted.mat')
%load('./Artifacts/all_core_rxns_CT.mat')
%load('./Artifacts/all_core_rxns_PC.mat')

% Finding common metabolites between blood and Recon3D external metabolites

 ext_mets = find(contains(Recon3DModel.mets,'[e]')); % finding the metabolites in the extracellular compartments
 HMDB_ext(:,2) = Recon3DModel.metHMDBID(ext_mets); % finding HMDB ID of extracellular metabolites
 Pubchem_ext = Recon3DModel.metPubChemID(ext_mets);  % finding Pubchem ID of extracellular metabolites
 KEGG_ext =  Recon3DModel.metKEGGID(ext_mets);  % finding KEGG ID of extracellular metabolites

 % Import Blood_met.xlsx all sheets before moving further.
 
 A = Pubchem_HMDB(ismember(Pubchem_HMDB.HMDB, Bloodmet_full.HMDB_ID),:);
 B = HMDB_HMDB_ID(ismember(HMDB_HMDB_ID.HMDB, Bloodmet_full.HMDB_ID),:);
 C = KEGG_HMDBID(ismember(KEGG_HMDBID.HMDB, Bloodmet_full.HMDB_ID),:);
 D = Bloodmet_full(ismember(Bloodmet_full.NAME,string(Recon3DModel.metNames(ext_mets))),:);

 % Finding the mets of all IDs
 E = {};
 for i = 1:size(A,1)
    L = Recon3DModel.mets(strcmp(Recon3DModel.metPubChemID,string(A.Pubchem(i))));
    E{end+1} = L(contains(L,'[e]'));
 end

 for i = 1:size(B,1)
    L = Recon3DModel.mets(strcmp(Recon3DModel.metHMDBID,string(B.Query(i))));
    E{end+1} = L(contains(L,'[e]'));
 end

 for i = 1:size(C,1)
    L = Recon3DModel.mets(strcmp(Recon3DModel.metKEGGID,string(C.Query(i))));
    E{end+1} = L(contains(L,'[e]'));
 end

 for i = 1:size(D,1)
    L = Recon3DModel.mets(strcmp(Recon3DModel.metNames,D.NAME(i)));
    E{end+1} = L(contains(L,'[e]'));
 end

 E = E';

 % Finding the unique mets (loop because some cells have 2-3 elements)
 E1 = {};
 for i = 1:numel(E)
     if numel(E{i}) == 1
        E1{end+1} = E{i};
     else
         for j = 1:numel(E{i})
            E1{end+1} = E{i}{j};
         end
     end
 end
 E1 = E1';
 E1 = unique(string(E1));

bloodmets = E1;
fprintf('\n===== BLOOD METABOLITE MAPPING =====\n');

total_exp_mets = height(Bloodmet_full);
mapped_mets = numel(bloodmets);
num_total_mets = numel(Recon3DModel.mets);
fprintf('Total metabolites in Recon3D: %d\n', num_total_mets);
ext_idx = contains(Recon3DModel.mets,'[e]');
num_ext_mets = sum(ext_idx);

fprintf('Extracellular metabolites in Recon3D: %d\n', num_ext_mets);
fprintf('Total experimental metabolites: %d\n', total_exp_mets);
fprintf('Mapped to model (bloodmets): %d\n', mapped_mets);
fprintf('Blood metabolites mapped to model: %d\n', numel(bloodmets));
fprintf('Mapping efficiency: %.2f%%\n', (mapped_mets/total_exp_mets)*100);

hmdb_ids = string(Bloodmet_full.HMDB_ID);
hmdb_ids = hmdb_ids(hmdb_ids ~= "" & hmdb_ids ~= "NA");

unique_hmdb = unique(hmdb_ids);
num_unique_mets = numel(unique_hmdb);

fprintf('Clean unique metabolites (HMDB): %d\n', num_unique_mets);

% code for cores

%multidata_edit1 % get normalized data in req. format

ct = [23,11,5,6,9];
pc = [15,13,5,6,6];
ThS = 1;
coreRxn = [4886,5626,5627,7211]; % {'biomass_reaction','biomass_maintenance','biomass_maintenance_noTrTr','Demand for ATP, Cytosolic'}

all_CT = horzcat(MultiData(1).value(:,1:ct(1)), ...
    MultiData(2).value(:,1:ct(2)), ...
    MultiData(3).value(:,1:ct(3)), ...
    MultiData(4).value(:,1:ct(4)), ...
    MultiData(5).value(:,1:ct(5)));

all_PC = horzcat(MultiData(1).value(:,ct(1)+1:end), ...
    MultiData(2).value(:,ct(2)+1:end), ...
    MultiData(3).value(:,ct(3)+1:end), ...
    MultiData(4).value(:,ct(4)+1:end), ...
    MultiData(5).value(:,ct(5)+1:end));


Data_CT.context = all_CT.Properties.VariableNames;
Data_CT.genes = MultiData(1).gene;
Data_CT.value = str2double(table2array(all_CT));

Data_PC.context = all_PC.Properties.VariableNames;
Data_PC.genes = MultiData(1).gene;
Data_PC.value = str2double(table2array(all_PC));

%cores_CT = find_cores(Recon3DModel,Data_CT,ct,ThS,coreRxn);
%cores_PC = find_cores(Recon3DModel,Data_PC,pc,ThS,coreRxn);


[RxnImp_CT,cores_CT] = find_cores(Recon3DModel,Data_CT,ct,ThS,coreRxn);
[RxnImp_PC,cores_PC] = find_cores(Recon3DModel,Data_PC,pc,ThS,coreRxn);
%
mNames={'AD','SK','GN','OO','EN'}';
TissInterac={{'Bl'},{'Bl'},{'Bl'},{'GN'},{'Bl'}}';
tissues = {'AD','SK','GN','OO','EN'};
all_core_rxns_CT = {};

for t = 1:numel(tissues)
    core_logical_CT = cores_CT{t}; % logical vector for tissue t
    core_rxns_sent_CT = Recon3DModel.rxns(core_logical_CT); % reaction names
    core_rxns_CT = strcat(tissues{t}, '_', core_rxns_sent_CT); % add prefix
    all_core_rxns_CT = [all_core_rxns_CT; core_rxns_CT(:)];
end

all_core_rxns_PC = {};

for t = 1:numel(tissues)
    core_logical_PC = cores_PC{t}; % logical vector for tissue t
    core_rxns_sent_PC = Recon3DModel.rxns(core_logical_PC); % reaction names
    core_rxns_PC = strcat(tissues{t}, '_', core_rxns_sent_PC); % add prefix
    all_core_rxns_PC = [all_core_rxns_PC; core_rxns_PC(:)];
end
%% Blood met constraints
BloodMetCons = struct();

%available in Recon3D
BloodMetCons.exc_mets = extractAfter(Recon3DModel.rxns(startsWith(Recon3DModel.rxns,'EX_')),'EX_');
BloodMetCons.lb = Recon3DModel.lb(startsWith(Recon3DModel.rxns,'EX_'));
BloodMetCons.ub = Recon3DModel.ub(startsWith(Recon3DModel.rxns,'EX_'));

% %from blood metabolomics
flux_mets = readtable('Bloodmets_constraints.xlsx',"Sheet","Normal");
Mets = flux_mets.Metabolite;

% Getting metabolites present in Recon3DModel for which the metabolomics data
% is available
A = ismember(Recon3DModel.metKEGGID,flux_mets.KEGGID);
A_mets = Recon3DModel.mets(A);
mets = A_mets(find(contains(A_mets,'[e]')));

for i=1:numel(BloodMetCons.exc_mets)
    meti = BloodMetCons.exc_mets(i);
    if contains(meti,bloodmets)
        id = find(ismember(meti,mets));
        if ~isempty(id)
            BloodMetCons.lb(i) = -10;
            BloodMetCons.ub(i) = 1000;
        else
            BloodMetCons.lb(i) = 0;
            BloodMetCons.ub(i) = 1000;
        end
    else
        BloodMetCons.lb(i) = 0;
        BloodMetCons.ub(i) = 0;
    end
end

BloodMetCons_CT = {BloodMetCons,BloodMetCons,BloodMetCons,{},BloodMetCons};

% %from blood metabolomics
flux_mets_PC = readtable('Bloodmets_constraints.xlsx','Sheet','PCOS');
Mets = flux_mets_PC.Metabolite;

% Getting metabolites present in Recon3DModel for which the metabolomics data
% is available
A = ismember(string(Recon3DModel.metPubChemID),string(flux_mets_PC.pubchem_id));
A_mets = Recon3DModel.mets(A);
mets = A_mets(find(contains(A_mets,'[e]')));


for i=1:numel(BloodMetCons.exc_mets)
    meti = BloodMetCons.exc_mets(i);
    if contains(meti,bloodmets)
        id = find(ismember(meti,mets));
        if ~isempty(id)
            BloodMetCons.lb(i) = -10;
            BloodMetCons.ub(i) = 1000;
        else
            BloodMetCons.lb(i) = 0;
            BloodMetCons.ub(i) = 1000;
        end
    else
        BloodMetCons.lb(i) = 0;
        BloodMetCons.ub(i) = 0;
    end
end

BloodMetCons_PC = {BloodMetCons,BloodMetCons,BloodMetCons,{},BloodMetCons};

%% Sink mets
sink = cellstr(setdiff(BloodMetCons.exc_mets,bloodmets));
sinkMets_y ={{},{},{},sink,{}}; % OO-compartment also
sinkMets_n = {}; % OO-GN only
tol = 1e-4;


%%
%[Model_CT_y,BlockedCoreRxns_CT_y] = BuildMultiTissueModel_1(Recon3DModel,cores_CT,mNames,TissInterac,BloodMetCons_CT,sinkMets_y,tol);
% save('CT_y.mat', 'Model_CT_y', 'BlockedCoreRxns_CT_y');
[Model_CT_n,BlockedCoreRxns_CT_n] = BuildMultiTissueModel(Recon3DModel,cores_CT,mNames,TissInterac,BloodMetCons_CT,sinkMets_n,tol);
% save('CT_n.mat', 'Model_CT_n','BlockedCoreRxns_CT_n');
%[Model_PC_y,BlockedCoreRxns_PC_y] = BuildMultiTissueModel_1(Recon3DModel,cores_PC,mNames,TissInterac,BloodMetCons_PC,sinkMets_y,tol);
% save('PC_y.mat', 'Model_PC_y','BlockedCoreRxns_PC_y');
[Model_PC_n,BlockedCoreRxns_PC_n] = BuildMultiTissueModel(Recon3DModel,cores_PC,mNames,TissInterac,BloodMetCons_PC,sinkMets_n,tol);
% save('PC_n.mat', 'Model_PC_n','BlockedCoreRxns_PC_n');
core_rxns_in_Model_CT_n = intersect(all_core_rxns_CT, Model_CT_n.rxns);
core_rxns_in_Model_PC_n = intersect(all_core_rxns_PC, Model_PC_n.rxns);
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

%% Integrating RS module to PCOS module
IndModels_PC_RS = RS_to_IndModel(IndModels_PC,RSmodel_Recon3D1_loopless,mNames,TissInterac);
%%
AD_PC_RS = IndModels_PC_RS{1,1};
SK_PC_RS = IndModels_PC_RS{2,1};
GN_PC_RS = IndModels_PC_RS{3,1};
OO_PC_RS = IndModels_PC_RS{4,1};
EN_PC_RS = IndModels_PC_RS{5,1};

%%
[id_AD_PC_RS,~,incons_rxnName_AD_PC_RS] = do_consistency_checks(AD_PC_RS);
[id_SK_PC_RS,~,incons_rxnName_SK_PC_RS] = do_consistency_checks(SK_PC_RS);
[id_GN_PC_RS,~,incons_rxnName_GN_PC_RS] = do_consistency_checks(GN_PC_RS);
[id_OO_PC_RS,~,incons_rxnName_OO_PC_RS] = do_consistency_checks(OO_PC_RS);
[id_EN_PC_RS,~,incons_rxnName_EN_PC_RS] = do_consistency_checks(EN_PC_RS);

%% 

[AD_PC_RS_con,~,~]  = SprintGapFiller(AD_PC_RS,repelem(1,numel(AD_PC_RS.rxns))');
[SK_PC_RS_con,~,~]  = SprintGapFiller(SK_PC_RS,repelem(1,numel(SK_PC_RS.rxns))');
[GN_PC_RS_con,~,~]  = SprintGapFiller(GN_PC_RS,repelem(1,numel(GN_PC_RS.rxns))');
[OO_PC_RS_con,~,~]  = SprintGapFiller(OO_PC_RS,repelem(1,numel(OO_PC_RS.rxns))');
[EN_PC_RS_con,~,~]  = SprintGapFiller(EN_PC_RS,repelem(1,numel(EN_PC_RS.rxns))');
%% 
function [RxnImp,cores] = find_cores(ref_model,Data,A,ThS,coreRxn)

[RxnImp,~] = GiniReactionImportance(Data,ref_model,'FASTCORE',75,25,ThS,coreRxn); % finding rxnImp by calculating gini coefficients

cores = {};
a = 0;
for i=1:numel(A)
    weights = mean(RxnImp(:,1+a:a+A(i)),2)>=0.5;
    cores(end+1) = {weights};
    a = a + A(i);     
end

end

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