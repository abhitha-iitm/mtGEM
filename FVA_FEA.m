function FEA_res = FVA_FEA(CT_model,PC_model,a,b)

A = CT_model.rxns;
B = PC_model.rxns;
[inter,iA,iB] = intersect(A,B,'stable');
tic
[min_A,max_A] = fluxVariability(CT_model,'rxnNameList',inter);
[min_B,max_B] = fluxVariability(PC_model,'rxnNameList',inter);
toc
FSr = (max_A - min_A)./(max_B - min_B);

Dys_rxns = inter(FSr <= b | FSr>=a);

index = [];
for i = 1:numel(Dys_rxns)
    index(end+1,1) = find(strcmp(CT_model.rxns,Dys_rxns(i)));
end

FEA_res = FEA(CT_model,index,'subSystems');

end