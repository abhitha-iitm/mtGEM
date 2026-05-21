%% hjs

loc = "E:/project/";

AD_down = readtable(loc+"kl_sheet.xlsx",'Sheet','AD_down');
AD_rxns_d = AD_down.rxns;
AD_up = readtable(loc+"kl_sheet.xlsx",'Sheet','AD_up');
AD_rxns_u = AD_up.rxns;

SK_down = readtable(loc+"kl_sheet.xlsx",'Sheet','SK_down');
SK_rxns_d = SK_down.rxns;
SK_up = readtable(loc+"kl_sheet.xlsx",'Sheet','SK_up');
SK_rxns_u = SK_up.rxns;

GN_down = readtable(loc+"kl_sheet.xlsx",'Sheet','GN_down');
GN_rxns_d = GN_down.rxns;
GN_up = readtable(loc+"kl_sheet.xlsx",'Sheet','GN_up');
GN_rxns_u = GN_up.rxns;

OO_down = readtable(loc+"kl_sheet.xlsx",'Sheet','OO_down');
OO_rxns_d = OO_down.rxns;
OO_up = readtable(loc+"kl_sheet.xlsx",'Sheet','OO_up');
OO_rxns_u = OO_up.rxns;

EN_down = readtable(loc+"kl_sheet.xlsx",'Sheet','EN_down');
EN_rxns_d = EN_down.rxns;
EN_up = readtable(loc+"kl_sheet.xlsx",'Sheet','EN_up');
EN_rxns_u = EN_up.rxns;


%% 
AD_rxn = [AD_rxns_d;AD_rxns_u];
[~,AD_FEA] = get_reqs(AD_CT,[AD_down;AD_up],AD_rxn,'AD_');
SK_rxn = [SK_rxns_d;SK_rxns_u];
[~,SK_FEA] = get_reqs(SK_CT,[SK_down;SK_up],SK_rxn,'SK_');
GN_rxn = [GN_rxns_d;GN_rxns_u];
[~,GN_FEA] = get_reqs(GN_CT,[GN_down;GN_up],GN_rxn,'GN_');
OO_rxn = [OO_rxns_d;OO_rxns_u];
[~,OO_FEA] = get_reqs(OO_CT,[OO_down;OO_up],OO_rxn,'OO_');
EN_rxn = [EN_rxns_d;EN_rxns_u];
[~,EN_FEA] = get_reqs(EN_CT,[EN_down;EN_up],EN_rxn,'EN_');


%% 

all_subsystem = unique(string(Recon3DModel.subSystems));

table_subs = table();
table_subs(:,end+1) = table(all_subsystem);
all_FEA = {AD_FEA,SK_FEA,GN_FEA,OO_FEA,EN_FEA};
for i=1:5
    curr_FEA = all_FEA{i};
    curr_subs = curr_FEA(2:end,3);
    curr_subs_en = curr_FEA(2:end,4);
    for j=1:numel(all_subsystem)
        ind = find(contains(curr_subs,all_subsystem(j)));
        if ~isempty(ind)
            table_subs(j,i+1) = curr_subs_en(ind);
        else
            table_subs(j,i+1) = table(0);
        end
    end
end
%%
function [table1,subs_enrich] = get_reqs(model,ref_table,rxns,mName)
    
ref_rxns = ref_table.rxns;
table1 = table();
index = [];
for i=1:numel(rxns)
    %ind = find(strcmp(ref_rxns,strcat([mName,char(rxns(i))])));
    ind = find(strcmp(ref_rxns,rxns(i)));
    table1(end+1,:) = ref_table(ind,:);
    index(end+1,1) = find(strcmp(model.rxns,rxns(i)));
end

subs_enrich = FEA(model,index,'subSystems');

end