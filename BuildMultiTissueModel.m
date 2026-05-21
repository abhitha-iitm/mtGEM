% This code builds a multi-tissue model using the input core reactions and
% metabolomics data. The steps followed are as given below:
%1) For each tissue:
%   Remove all the exchange reactions
%   Rename all the mets and rxns to have a prefix as the tissue name
%   Add new transport reactions that connect the interacting tissues
%   If the interacting tissue is blood, then include the metabolomics
%       constraints too on top of the transport reactions
%2) Add exchange reactions for the blood compartment

function [contextModel,BlockedCoreRxns] = BuildMultiTissueModel(GEM,cores,mNames,TissInterac,BloodMetCons,sinkMets,tol,probType,solveTime)
% USAGE:
%   [Model,BlockedCoreRxns] = BuildMultiTissueModel(GEM,cores,mNames,TissInterac,BloodMetCons,sinkMets,tol)
%
% INPUTS:
%   GEM:          COBRA model structure defining the genome-scale metabolic
%                 model. All the exchange reactions should have a prefix,
%                 "EX_".
%   cores:        A Matlab cell consisting of binary vectors indicating the
%                 core reactions in the GEM for the respective tissues
%   mNames:       Names of the tissues (The reactions and metabolites will be
%                 renamed after this)
%   TissInterac:  A Matlab cell with tissue interaction details. The order
%                 and nomenclature has to be same as that of mNames.(Bl stands for blood)
%                 (Note: If tissueA and tissueB interacts TissueInterac should
%                 have either tissueA-tissueB or tissueB-tissueA not both)
%   BloodMetCons: A Matlab stucture indicating the blood metabolomics constraints
%                 with the following fields
%                   *exc_mets: list of exchange metabolites
%                   *lb:       Lower bounds of corresponding reactions in exc_rxns
%                   *ub:       Upper bounds of corresponding reactions in exc_rxns
%
% OPTIONAL INPUTS:
%   sinkMets:     A Matlab cell with details of metabolites for which sink
%                 reactions has to be added. It has to be same order as that of mNames
%   tol:          tolerance level (minimum absolute flux that has to be carried
%                 by all the reactions in the model) (Default: 1e-4)
%   probType:     String defining the problem type: "MILP" or "LP" (Default: LP)
%   solveTime:    Maximum solving time to be used if MILP is chosen as
%                 probType  (Default: 7200)
%
% OUTPUTS:
%   Model:           The final multi-tissue model
%   BlockedCoreRxns: Core reactions that cannot have absolute flux above the tol value
%
% .. Author:
%       - Trilochanaa M, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%       - Prashanth S, BioSystems Engineering and control (BiSECt) lab, IIT Madras
%       - Pavan Kumar S, BioSystems Engineering and control (BiSECt) lab, IIT Madras

if ~exist('tol', 'var') || isempty(tol)
    tol =1e-4;    
end

if ~exist('sinkMets', 'var') || isempty(sinkMets)
    sinkMets =cell(numel(mNames),1);    
end

if ~exist('probType', 'var') || isempty(probType)
    probType ='LP';    
end
if ~exist('solveTime', 'var') || isempty(solveTime)
    solveTime = 7200;    
end



IndModels={}; % empty cell to store the individual models
core=[];
for i=1:numel(mNames)
    m = GEM;
    curr_core = cores{i};
    
    % removing all the exchange reactions
    exc_rxns =startsWith(m.rxns,'EX_');
    m = removeRxns(m,m.rxns(exc_rxns));
    curr_core = curr_core(~exc_rxns);
    
    % renaming the metabolites and the reactions
    m.mets = append([mNames{i},'_'],m.mets);
    m.rxns = append([mNames{i},'_'],m.rxns);
    
    % adding the transport reactions based on the interactions the 
    % particular tissue makes (TissInterac)
    exMets = m.mets(endsWith(m.mets,'[e]'));
    exMetnames = m.metNames(endsWith(m.mets,'[e]'));
    CurrTissInterac = TissInterac{i};
    currMet = strrep(exMets,[mNames{i},'_'],'');
    for k = 1:numel(TissInterac{i})
        currMeti = strcat((repelem({[CurrTissInterac{k},'_']},numel(currMet)))',char(currMet));
        m = addMultipleMetabolites(m, currMeti,'metNames',exMetnames);
        rxnId = strcat((repelem({'Tr'},numel(currMet)))',currMet,(repelem({['_',mNames{i},'2',CurrTissInterac{k}]},numel(currMet)))');
        rxnName = strcat((repelem({'Transport'},numel(currMet)))',exMetnames,(repelem({['_',mNames{i},'2',CurrTissInterac{k}]},numel(currMet)))');
        metList = [exMets;currMeti];
        Stoi = [diag(repelem(-1,numel(rxnId)));diag(repelem(1,numel(rxnId)))];
        subsystem =strcat((repelem({'Transport,'},numel(currMet)))',(repelem({['_',mNames{i},'2',CurrTissInterac{k}]},numel(currMet)))');
        m = addMultipleReactions(m,rxnId,metList,Stoi,'rxnNames',rxnName,'subSystems',subsystem);
        curr_core = [curr_core;zeros(numel(currMet),1)]; % transport reaction is not a core reaction

        % Integrating blood metabolomics for transport reactions
        BloodMetCons_tissue = BloodMetCons{i};
        Tr_ind = find(contains(m.rxns,{['_',mNames{i},'2',CurrTissInterac{k}]}));
        if ~isempty(BloodMetCons_tissue)
            for h = 1:numel(currMet)
                ind = find(strcmp(BloodMetCons_tissue.exc_mets,currMet{h}));
                if ~isempty(ind)
                    m.lb(Tr_ind(h)) = BloodMetCons_tissue.lb(ind);
                    m.ub(Tr_ind(h)) = BloodMetCons_tissue.ub(ind);
                end
            end
        end
    end

    % adding sink reactions
    if ~isempty(sinkMets{i})
        CurrsinkMets = strcat(mNames{i},'_',sinkMets{i});
        m = addMultipleMetabolites(m, setdiff(CurrsinkMets,m.mets));
        rxnId_sink = strcat((repelem({'sink_'},numel(CurrsinkMets)))',CurrsinkMets);
        Stoi_sink = [diag(repelem(-1,numel(CurrsinkMets)))];
        subsystem = strcat((repelem({'sink_'},numel(CurrsinkMets)))',(repelem({['_',mNames{i}]},numel(CurrsinkMets)))');
        m = addMultipleReactions(m,rxnId_sink,CurrsinkMets,Stoi_sink,'rxnNames',rxnId_sink,'subSystems',subsystem);
        curr_core = [curr_core;zeros(numel(CurrsinkMets),1)]; % sink reaction is not a core reaction
    end

    % adding tissue names to genes
    m.genes = strcat((mNames{i}),'_',m.genes);

    IndModels(i) = {m};
    core =[core;curr_core];
end

Model = IndModels{1,1};
for i=2:numel(IndModels)
    Model=mergeTwoModels(Model,IndModels{1,i});
end
if numel(Model.rxns)~=numel(core)
    error('Reaction count and core reactions does not match')
end

% adding blood metabolite exchange reaction
BlMet_ = currMet;
BlMet = strcat((repelem({'Bl_'},numel(BlMet_)))',char(BlMet_));
rxnId = strcat((repelem({'EX_'},numel(BlMet_)))',char(BlMet));
rxnName = strcat((repelem({'EX_'},numel(BlMet_)))',char(exMetnames));
Stoi = diag(repelem(-1,numel(BlMet)));
subsystem = strcat((repelem({'Blood Exchange reaction'},numel(BlMet_))));
Model = addMultipleReactions(Model,rxnId,BlMet,Stoi,'rxnNames',rxnName,'subSystems',subsystem);
core = [core;zeros(numel(BlMet),1)];% blood metabolite exchange is not a core reaction

if numel(Model.rxns)~=numel(core)
    error('Reaction count and core reactions does not match')
end


[contextModel,BlockedCoreRxns] = SprintGapFiller(Model,find(core),tol,{},{},{},probType,solveTime);
end