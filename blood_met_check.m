%% Blood met check


% loc = "E:/project/";
% 
% AD_CT_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','AD_CT');
% AD_PC_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','AD_PC');
% SK_CT_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','SK_CT');
% SK_PC_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','SK_PC');
% GN_CT_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','GN_CT');
% GN_PC_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','GN_PC');
% EN_CT_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','EN_CT');
% EN_PC_table = readtable(loc+"Optgp_data/EX_Bl_",'Sheet','EN_PC');

fluxmetsumAD_CT = readtable("C:\Users\BISECT\OneDrive\E drive\MTP\new_code_folder\results\new\met_fluxsum.xlsx",'Sheet','AD_CT');
fluxmetsumAD_CT = readtable("C:\Users\BISECT\OneDrive\E drive\MTP\new_code_folder\results\new\met_fluxsum.xlsx",'Sheet','AD_CT');


%%
AD_CT_med = median(AD_CT_table);
SK_CT_med = median(SK_CT_table);
GN_CT_med = median(GN_CT_table);
EN_CT_med = median(EN_CT_table);

all_bl_CT = Model_CT_n.rxns(find(startsWith(Model_CT_n.rxns,'EX_Bl')));

table_CT = table();
all_blmet_CT = {};
for i=1:numel(all_bl_CT)
    all_blmet_CT(end+1) = Recon3DModel.metNames(find(strcmp(Recon3DModel.mets,extractAfter(all_bl_CT(i),'EX_Bl_'))));
end
table_CT(:,end+1) = table(all_blmet_CT');
all_met_CT = {AD_CT_med,SK_CT_med,GN_CT_med,EN_CT_med};
for i=1:numel(all_met_CT)
    curr_file = all_met_CT{i};
    curr_met = curr_file.Properties.VariableNames();
    curr_met = strrep(curr_met,'_e_','[e]');
    curr_med = curr_file(1,:);
    for j=1:numel(all_bl_CT)
        ind = find(contains(curr_met,all_bl_CT(j)));
        if ~isempty(ind)
            table_CT(j,i+1) = curr_med(:,ind);
        else
            table_CT(j,i+1) = table(0);
        end
    end
end
table_CT = rows2vars(table_CT);
table_CT(:,end+1) = sum(table_CT(:,2:5));

%%
AD_PC_med = median(AD_PC_table);
SK_PC_med = median(SK_PC_table);
GN_PC_med = median(GN_PC_table);
EN_PC_med = median(EN_PC_table);

all_bl_PC = Model_PC_n.rxns(find(startsWith(Model_PC_n.rxns,'EX_Bl')));

table_PC = table();
all_blmet_PC = {};
for i=1:numel(all_bl_PC)
    all_blmet_PC(end+1) = Recon3DModel.metNames(find(strcmp(Recon3DModel.mets,extractAfter(all_bl_PC(i),'EX_Bl_'))));
end
table_PC(:,end+1) = table(all_blmet_PC');
all_met_PC = {AD_PC_med,SK_PC_med,GN_PC_med,EN_PC_med};
for i=1:numel(all_met_PC)
    curr_file = all_met_PC{i};
    curr_met = curr_file.Properties.VariableNames();
    curr_met = strrep(curr_met,'_e_','[e]');
    curr_med = curr_file(1,:);
    for j=1:numel(all_bl_PC)
        ind = find(contains(curr_met,all_bl_PC(j)));
        if ~isempty(ind)
            table_PC(j,i+1) = curr_med(:,ind);
        else
            table_PC(j,i+1) = table(0);
        end
    end
end