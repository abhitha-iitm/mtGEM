% this code creates a variable MultiData that will further be used for
% building the models. MultiData will have the details of Recon genes and
% the corresponding expression levels in each of the samples
clear
load('../data/Reconmodel.mat');
genes = Recon3DModel.genes;

loc = "../data/";
AD_table = readtable(loc+"AD_norm.xlsx");
AD_genes = string(AD_table.gene_ncbi);
AD_context = AD_table.Properties.VariableNames(5:end)';
AD_value = AD_table(:,5:end);
AD_Tissue = 'Adipose';

SK_table = readtable(loc+"SK_norm.xlsx");
SK_genes = string(SK_table.gene_ncbi);
SK_context = SK_table.Properties.VariableNames(5:end)';
SK_value = SK_table(:,5:end);
SK_Tissue = 'Skeletal muscle';

GN_table = readtable(loc+"GN_norm.xlsx");
GN_genes = string(GN_table.gene_ncbi);
GN_context = GN_table.Properties.VariableNames(5:end)';
GN_value = GN_table(:,5:end);
GN_Tissue = 'Granulosa';

OO_table = readtable(loc+"OO_norm.xlsx");
OO_genes = string(OO_table.gene_ncbi);
OO_context = OO_table.Properties.VariableNames(5:end)';
OO_value = OO_table(:,5:end);
OO_Tissue = 'Oocyte';

EN_table = readtable(loc+"EN_norm.xlsx");
EN_genes = string(EN_table.gene_ncbi);
EN_context = EN_table.Properties.VariableNames(5:end)';
EN_value = EN_table(:,5:end);
EN_Tissue = 'Endometrium';

MultiData = ([]);
MultiData(1).value = genessort(genes,AD_genes,AD_value,size(AD_value,2));
MultiData(2).value = genessort(genes,SK_genes,SK_value,size(SK_value,2));
MultiData(3).value = genessort(genes,GN_genes,GN_value,size(GN_value,2));
MultiData(4).value = genessort(genes,OO_genes,OO_value,size(OO_value,2));
MultiData(5).value = genessort(genes,EN_genes,EN_value,size(EN_value,2));

MultiData(1).gene = genes;
MultiData(2).gene = genes;
MultiData(3).gene = genes;
MultiData(4).gene = genes;
MultiData(5).gene = genes;

MultiData(1).context = AD_context;
MultiData(2).context = SK_context;
MultiData(3).context = GN_context;
MultiData(4).context = OO_context;
MultiData(5).context = EN_context;

MultiData(1).Tissue = AD_Tissue;
MultiData(2).Tissue = SK_Tissue;
MultiData(3).Tissue = GN_Tissue;
MultiData(4).Tissue = OO_Tissue;
MultiData(5).Tissue = EN_Tissue;
save('./Artifacts/MultiData_sorted.mat','MultiData')

function [new_value] = genessort(genes,data_genes,data,a)

varTypes = ["string"];
varTypes = repelem(varTypes,1,a);
varNames = data.Properties.VariableNames;
new_value = table('Size',[numel(genes),a],'VariableTypes',varTypes,'VariableNames',varNames);
for i=1:numel(genes)
    ind = find(strcmp(genes(i),data_genes));
    if isempty(ind)==1
        new_value(i,1:a) = repelem(table(0),1,a);
    else 
        new_value(i,1:a) = data(ind(1),1:a);
    end
end
end