function MRSCont = osp_ModelProcedureAIC(MRSCont,ModelProcedureList)
%% osp_ModelProcedureAIC(MRSCont,ModelProcedureList)
%   This function runs OspreyFit along the main axis of the MRSI scan to
%   generate the AIC values for the model procedures parsed in the list.
%   This helps the user to pick the correct ModelProcedure for their data.
%
%
%   USAGE:
%      osp_ModelProcedureAIC(MRSCont,ModelProcedureList)
%
%   INPUTS:
%       MRSCont                 = Osprey MRS data container.
%       ModelProcedureList      = Cell array with path to ModelProcedures
%
%   AUTHOR:
%       Helge Zoellner (Johns Hopkins University, 2026-11-05)
%       hzoelln2@jhmi.edu
%% Error handling

if ~MRSCont.flags.didLoadData
    error('Trying to perform AIC analysis, but the MRS container is not prepared. Run OspreyMRSI(jobFilePath,''11'',1) first');
end
if ~MRSCont.flags.didCoreg
    error('Trying to perform AIC analysis, but the MRS container is not prepared. Run OspreyMRSI(jobFilePath,''11'',1) first');
end
if ~MRSCont.flags.didSeg
    error('Trying to perform AIC analysis, but the MRS container is not prepared. Run OspreyMRSI(jobFilePath,''11'',1) first');
end
if ~MRSCont.flags.didProcess
    error('Trying to perform AIC analysis, but the MRS container is not prepared. Run OspreyMRSI(jobFilePath,''11'',1) first');
end

%% Now lets prepare the mask
nXvoxels = MRSCont.processed.(MRSCont.opts.MRSI.LCM.MetabSpecName){1, 1}.nXvoxels;
nYvoxels = MRSCont.processed.(MRSCont.opts.MRSI.LCM.MetabSpecName){1, 1}.nYvoxels;
nZvoxels = MRSCont.processed.(MRSCont.opts.MRSI.LCM.MetabSpecName){1, 1}.nZvoxels;
centerCoord = [round(nXvoxels/2),round(nYvoxels/2),round(nZvoxels/2)];

brainMask = flip(flip(squeeze(MRSCont.seg.tissue.brain(1,:,:,:)),1),3);

MRSCont.MRSImask = zeros(size(brainMask));
MRSCont.MRSImask(1:nXvoxels,centerCoord(2),centerCoord(3)) = 1;
MRSCont.MRSImask(centerCoord(1),1:nYvoxels,centerCoord(3)) = 1;
MRSCont.MRSImask(centerCoord(1),centerCoord(2),1:nZvoxels) = 1;
MRSCont.MRSImask = MRSCont.MRSImask .* brainMask;

%% Run model procedures
for mm = 1 : length(ModelProcedureList)

    MRSCont = MRSI_gLCM_wrapper(MRSCont, ModelProcedureList{mm}, [], ...
                                MRSCont.opts.MRSI.LCM.BasisSetFile, MRSCont.opts.MRSI.LCM.MetabSpecName,...
                                MRSCont.opts.MRSI.LCM.parallelComputing,MRSCont.opts.MRSI.LCM.zerofill,1);

    MRSCont.fit.AICtestResults{mm}=MRSCont.fit.AICtest;
end

 MRSCont.fit = rmfield(MRSCont.fit,'AICtest');

 %% Get AIC, AIC_c, BIC, fitQAnumber
 for mm = 1 : length(ModelProcedureList)
     for vv = 1 : length(MRSCont.fit.AICtestResults{1, 1})
        MRSCont.fit.AIC(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.AIC;
        MRSCont.fit.AIC_c(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.AIC_c;
        MRSCont.fit.BIC(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.BIC;
        MRSCont.fit.rAIC(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.rAIC;
        MRSCont.fit.rAIC_c(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.rAIC_c;
        MRSCont.fit.rBIC(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.rBIC;
        MRSCont.fit.fitQAnumber(vv,mm) = MRSCont.fit.AICtestResults{mm}{vv}.Model{MRSCont.fit.AICtestResults{mm}{vv}.step}.fitQAnumber;
     end
 end
end