%initCobraToolbox

%load('MultiData_sorted.mat')
load('Reconmodel.mat')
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

%% Tissue model building

[Models_CT_tog,RxnImp_CT] = get_models_sprint(Recon3DModel,Data_CT,ct,1,coreRxn);

%[Models_PC_tog,RxnImp_PC] = get_models_sprint(Recon3DModel,Data_PC,pc,1,coreRxn);


%% Models

Model_AD_CT = Models_CT_tog{1,1};
Model_AD_PC = Models_PC_tog{1,1};

Model_SK_CT = Models_CT_tog{1,2};
Model_SK_PC = Models_PC_tog{1,2};

Model_GN_CT = Models_CT_tog{1,3};
Model_GN_PC = Models_PC_tog{1,3};

Model_OO_CT = Models_CT_tog{1,4};
Model_OO_PC = Models_PC_tog{1,4};

Model_EN_CT = Models_CT_tog{1,5};
Model_EN_PC = Models_PC_tog{1,5};
