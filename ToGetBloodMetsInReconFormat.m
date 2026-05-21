% This code gets the list of all the blood metabolites in recon format
% the final results are stored in './Artifacts/blood_metabolites'
%% get bloodmets
load('../data/Reconmodel.mat')
load('../data/RSmodel_Recon3D1_loopless.mat')
Pubchem_HMDB = readtable('../data/Blood_met.xlsx','Sheet','Pubchem_HMDB');
HMDB_HMDB_ID = readtable('../data/Blood_met.xlsx','Sheet','HMDB_HMDBID');
KEGG_HMDBID = readtable('../data/Blood_met.xlsx','Sheet','KEGG_HMDB');
Bloodmet_full = readtable('../data/Blood_met.xlsx','Sheet','Bloodmet_full');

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
save('./Artifacts/blood_metabolites','bloodmets')