% this code derives the core reactions (using localgini) and the blood metabolites
% contratints for all the tissues in both normal and pcos condition
% The derived results are stored in './Artifacts/BloodMetConsAndCores'
%% code for cores
load('./Artifacts/MultiData_sorted')
load('./Artifacts/blood_metabolites')
load('../data/Reconmodel.mat')
ct = [23,11,5,6,9];
pc = [15,13,5,6,6];

% thresholding at gene level
ThS = 1;

% manually added core reactions
coreRxn = [4886,5626,5627,7211]; % {'biomass_reaction','biomass_maintenance','biomass_maintenance_noTrTr','Demand for ATP, Cytosolic'}

% concatenating all the tissue data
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

% getting in struct format
Data_CT.context = all_CT.Properties.VariableNames;
Data_CT.genes = MultiData(1).gene;
Data_CT.value = str2double(table2array(all_CT));

Data_PC.context = all_PC.Properties.VariableNames;
Data_PC.genes = MultiData(1).gene;
Data_PC.value = str2double(table2array(all_PC));

cores_CT = find_cores(Recon3DModel,Data_CT,ct,ThS,coreRxn);
cores_PC = find_cores(Recon3DModel,Data_PC,pc,ThS,coreRxn);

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
save('./Artifacts/all_core_rxns_CT.mat', 'all_core_rxns_CT');
save('./Artifacts/all_core_rxns_PC.mat', 'all_core_rxns_PC');


%% Blood met constraints
BloodMetCons = struct();

%available in Recon3D
BloodMetCons.exc_mets = extractAfter(Recon3DModel.rxns(startsWith(Recon3DModel.rxns,'EX_')),'EX_');
BloodMetCons.lb = Recon3DModel.lb(startsWith(Recon3DModel.rxns,'EX_'));
BloodMetCons.ub = Recon3DModel.ub(startsWith(Recon3DModel.rxns,'EX_'));

% %from blood metabolomics
flux_mets = readtable('../data/Bloodmets_constraints.xlsx',"Sheet","Normal");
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
save('./Artifacts/BloodMetConsAndCores','BloodMetCons_PC','BloodMetCons_CT','cores_CT','cores_PC')



function [cores] = find_cores(ref_model,Data,A,ThS,coreRxn)

[RxnImp,~] = GiniReactionImportance(Data,ref_model,'FASTCORE',75,25,ThS,coreRxn); % finding rxnImp by calculating gini coefficients

cores = {};
a = 0;
for i=1:numel(A)
    weights = mean(RxnImp(:,1+a:a+A(i)),2)>=0.5;
    cores(end+1) = {weights};
    a = a + A(i);     
end

end

