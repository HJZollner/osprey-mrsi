% This script automatically the raw figures of the analysis of the Osprey MRSI example
% data which is presented in the manuscript 'Fully automated open-source
% analysis and interactive visualization of magnetic resonance spectroscopic imaging (MRSI) data in Osprey-MRSI'
% by Zollner et al. 2026.
% 
%   PREREQUISITS:
%   Osprey MRSI Matlab path (https://github.com/HJZollner/osprey-mrsi)
%   You have to run the RunAllDatasets.m script located in the 'osprey-mrsi/exampledata' folder first.
%
%   AUTHOR:
%       Dr. Helge Zollner (Johns Hopkins University, 2025-03-06)
%       hzoelln2@jhmi.edu
%
%
%   HISTORY:
%       2026-03-25: First version of the code.

assert(exist('OspreyMRSI')>0,'Please ensure that the osprey-mrsi folder (and subfolders) have been added to the MATLAB path')
assert(strlength(which((fullfile('exampledata','mrsi','Philips','TE_15_braino_phantom','derivatives','jobMRSI_TE_30_in_vitro_P_NII_ax.mat'))))>0, 'Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')

FigurePath = which(fullfile(which(fullfile('exampledata','ManuscriptFigures.m'))));
FigurePath = strrep(FigurePath,'ManuscriptFigures.m','ManuscriptFigures');
if ~exist(FigurePath,'dir')
    mkdir(FigurePath);
end
%% In Vitro Scan Philips
assert(strlength(which((fullfile('exampledata','mrsi','Philips','TE_15_braino_phantom','derivatives','jobMRSI_TE_15_in_vitro_SPARSDAT.mat'))))>0, 'Philips in vitro results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Philips','TE_15_braino_phantom','derivatives','jobMRSI_TE_15_in_vitro_SPARSDAT.mat')));

out = osp_plotQuickmapsOverlay(MRSCont,'w','H2O',1,5,1,0,'T1w_rMRSI',0.8,0,1,'neurological', 178000);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Overlay_QuickWater.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Overlay_QuickWater.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,13,1;], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_1.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_1.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,13,2;], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_2.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_2.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,13,3;], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_3.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_3.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,13,4;], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_4.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_4.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,13,5], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_5.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_5.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[11,15,1;11,15,2;11,15,3;11,15,4;11,15,5], 'T1w_rMRSI','OspreyProcess','w','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 0.5 0.5]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_all.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Voxel_all.fig'),'fig');
close(gcf);

%% Phantom scan GE ACR & Braino
assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_30_phantom_acr','derivatives_sag','jobMRSI_TE_30_in_vitro_P_NII_sag.mat'))))>0, 'GE saggital in vitro results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','GE','TE_30_phantom_acr','derivatives_sag','jobMRSI_TE_30_in_vitro_P_NII_sag.mat')));
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 1, 0, 0, 0,1,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_GE_ACR_mask.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_GE_ACR_mask_sag.fig'),'fig');
close(gcf);


assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_30_phantom_acr','derivatives_ax','jobMRSI_TE_30_in_vitro_P_NII_ax.mat'))))>0, 'GE axial in vitro results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','GE','TE_30_phantom_acr','derivatives_ax','jobMRSI_TE_30_in_vitro_P_NII_ax.mat')));
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 1, 0, 0, 0,1,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_GE_ACR_mask_ax.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_GE_ACR_mask_ax.fig'),'fig');
close(gcf);

assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_30_phantom_braino','derivatives_ax','jobMRSI_TE_30_in_vitro_P_NII.mat'))))>0, 'GE braino in vitro results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','GE','TE_30_phantom_braino','derivatives_ax','jobMRSI_TE_30_in_vitro_P_NII.mat')));

out = osp_plotSpecAndLocMRSI(MRSCont,[7,6,3;], 'T1w_rMRSI','OspreyProcess','A','Fit3D',0,0,0,0,1);

%% In Vitro scan Siemens ACR
assert(strlength(which((fullfile('exampledata','mrsi','Siemens','TE_40_phantom_acr','derivatives','jobMRSI_TE_40_in_vitro_RDA_NII.mat'))))>0, 'Siemens in vitro results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Siemens','TE_40_phantom_acr','derivatives','jobMRSI_TE_40_in_vitro_RDA_NII.mat')))

out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 1, 0, 0, 0,2,2);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_7_Siemens_ACR_mask_ax.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_7_Siemens_ACR_mask_ax.fig'),'fig');
close(gcf);

%% In vivo medium-TE MRSI dataset figures
assert(strlength(which((fullfile('exampledata','mrsi','Philips','TE_70','derivatives','jobMRSI_TE_70_SPARSDAT.mat'))))>0, 'Philips in vitro medium-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Philips','TE_70','derivatives','jobMRSI_TE_70_SPARSDAT.mat')));

% Segmentation & Coregistration
slice = 4;
out = osp_plotSegmentationOverlay(MRSCont,'fCSF',slice,slice,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_fCSF.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_fCSF.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fWM',slice,slice,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_fWM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_fWM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_fGM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_fGM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_seg_colorbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_seg_colorbar.fig'),'fig');
close(gcf);
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSIloc', 0, 0, 1, 1,slice,slice);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_mask.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_mask.fig'),'fig');
close(gcf);

% Spectra [25,23,4;15,19,4]
out = osp_plotSpecAndLocMRSI(MRSCont,[25,23,4;15,19,4], 'T1w_rMRSIloc','OspreyLoad','AFID','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_Raw.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_Raw.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[25,23,4;15,19,4], 'T1w_rMRSIloc','OspreyProcess','AFID','Fit3D',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_Proc.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_Proc.fig'),'fig');
close(gcf);

out = osp_plotSpecAndLocMRSI(MRSCont,[25,23,4;15,19,4], 'T1w_rMRSIloc','OspreyFit','metab','Fit1DStack',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_Fit.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_Fit.fig'),'fig');
close(gcf);

% QC maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'GlobalQC','QC',slice,slice,1,1,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_GlobalQC_colorbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_GlobalQC_colorbar.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'GlobalQC','QC',slice,slice,1,1,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_GlobalQC.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_GlobalQC.fig'),'fig');
close(gcf);

% Metabolite maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA_Acetyl',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA_Acetyl',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr_methyl',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr_methyl',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho_methyl',slice,slice,1,4,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho_methyl',slice,slice,1,4,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_cbar.fig'),'fig');
close(gcf);

% CRLB
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA_Acetyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA_Acetyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tNAA_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCr_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho_methyl',slice,slice,1,50,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_cbar_CRLBs.fig'),'fig');
close(gcf);

% Atlas
% Run the follwoing coment and pick thalamus at 33%
% out = osp_plotInteractiveAtlasAnalysis(MRSCont,1,'TissCorrWaterScaled',MRSCont.opts.MRSI.atlas.metabolites,'T1w_rMRSI')
% set(gcf,'Renderer', 'painters');
% saveas(gcf,fullfile(FigurePath,'Figure_2_Atlas.pdf'),'pdf');
% close(gcf);


% Global
out = osp_plotGlobalConcentration(MRSCont,'tCho_methyl','TissCorrWaterScaled');
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_GlobalConc.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_2_tCho_GlobalConc.fig'),'fig');
close(gcf);

%% In vivo short-TE MRSI dataset figures.
assert(strlength(which((fullfile('exampledata','mrsi','Philips','TE_15','derivatives','jobMRSI_TE_15_SPARSDAT.mat'))))>0, 'Philips in vivo short-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Philips','TE_15','derivatives','jobMRSI_TE_15_SPARSDAT.mat')));

% Voxels Coreg
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSIloc', 1, 0, 0, 0,1,5);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_mask.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_mask.fig'),'fig');
close(gcf);


out = osp_plotSpecAndLocMRSI(MRSCont,[12,11,2;15,13,2;13,16,2;12,18,2], 'T1w_rMRSIloc','OspreyFit','metab','Fit1DStack',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_Fit.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_Fit.fig'),'fig');
close(gcf);


% Metabolite maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA',3,4,1,35,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA',3,4,1,35,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr',3,4,1,20,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr',3,4,1,20,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho',3,4,1,6,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho',3,4,1,6,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','mI',3,4,1,15,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','mI',3,4,1,15,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','Glx',3,4,1,25,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','Glx',3,4,1,25,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_cbar.fig'),'fig');
close(gcf);

% CRLB maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA',3,4,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA',3,4,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tNAA_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr',3,4,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr',3,4,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCr_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho',3,4,1,40,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho',3,4,1,40,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_tCho_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','mI',3,4,1,40,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','mI',3,4,1,40,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_mI_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','Glx',3,4,1,40,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','Glx',3,4,1,40,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'Figure_3_Glx_cbar_CRLBs.fig'),'fig');
close(gcf);

% Atlas
% Run the follwoing coment and pick thalamus at 25%
% out = osp_plotInteractiveAtlasAnalysis(MRSCont,1,'TissCorrWaterScaled',MRSCont.opts.MRSI.atlas.metabolites,'T1w_rMRSI')
% set(gcf,'Renderer', 'painters');
% saveas(gcf,fullfile(FigurePath,'Figure_3_Atlas.pdf'),'pdf');
% close(gcf);

%% In vivo GE MRSI datasets Supplementary Material
% short-TE MRSI dataset 30 ms
assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_30','derivatives','jobMRSI_TE_30_P_NII.mat'))))>0, 'GE in vivo short-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','GE','TE_30','derivatives','jobMRSI_TE_30_P_NII.mat')));
out = osp_plotSpecAndLocMRSI(MRSCont,[8,7,1;9,7,1;8,8,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_Fit_TE30.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_Fit_TE30.fig'),'fig');
close(gcf);

% medium-TE MRSI dataset 70 ms
assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_70','derivatives','jobMRSI_TE_70_P_NII.mat'))))>0, 'GE in vivo medium-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','GE','TE_70','derivatives','jobMRSI_TE_70_P_NII.mat')));
out = osp_plotSpecAndLocMRSI(MRSCont,[8,7,1;9,7,1;8,8,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_Fit_TE70.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_Fit_TE70.fig'),'fig');
close(gcf);

% Segmentation & Coregistration
slice = 1;
out = osp_plotSegmentationOverlay(MRSCont,'fCSF',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_fCSF.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_fCSF.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fWM',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_fWM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_fWM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_fGM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_fGM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSI',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_seg_colorbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_seg_colorbar.fig'),'fig');
close(gcf);
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 0, 0, 1, 1,slice,slice);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_mask_brain.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_mask_brain.fig'),'fig');
close(gcf);
% Voxels Coreg
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 1, 0, 0, 0,slice,slice);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_8_mask.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_8_mask.fig'),'fig');
close(gcf);

%% In vivo Siemens MRSI datasets Supplementary Material

% short-TE MRSI dataset 30 ms
assert(strlength(which((fullfile('exampledata','mrsi','Siemens','TE_35','derivatives','jobMRSI_TE_35_RDA_NII.mat'))))>0, 'Siemens in vivo short-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Siemens','TE_35','derivatives','jobMRSI_TE_35_RDA_NII.mat')));
out = osp_plotSpecAndLocMRSI(MRSCont,[9,8,1;10,8,1;11,8,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_1.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_1.fig'),'fig');
close(gcf);
out = osp_plotSpecAndLocMRSI(MRSCont,[9,9,1;10,9,1;11,9,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_2.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_2.fig'),'fig');
close(gcf);
out = osp_plotSpecAndLocMRSI(MRSCont,[9,8,1;10,8,1;11,8,1;9,9,1;10,9,1;11,9,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_3.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE35_3.fig'),'fig');
close(gcf);


% long-TE MRSI dataset TE 280 ms
assert(strlength(which((fullfile('exampledata','mrsi','Siemens','TE_280','derivatives','jobMRSI_TE_280_RDA_NII.mat'))))>0, 'Siemens in vivo long-TE results are missing. Please run the "osprey-mrsi/exampledata/RunAllDatasets.m" script before proceeding with the plots.')
load(which(fullfile('exampledata','mrsi','Siemens','TE_280','derivatives','jobMRSI_TE_280_RDA_NII.mat')));

out = osp_plotSpecAndLocMRSI(MRSCont,[9,8,1;10,8,1;11,8,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_1.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_1.fig'),'fig');
close(gcf);
out = osp_plotSpecAndLocMRSI(MRSCont,[9,9,1;10,9,1;11,9,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_2.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_2.fig'),'fig');
close(gcf);
out = osp_plotSpecAndLocMRSI(MRSCont,[9,8,1;10,8,1;11,8,1;9,9,1;10,9,1;11,9,1;], 'T1w_rMRSI','OspreyFit','metab','Fit1DStack',0,2,2,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_3.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_Fit_TE280_3.fig'),'fig');
close(gcf);

% Segmentation & Coregistration
slice = 1;
out = osp_plotSegmentationOverlay(MRSCont,'fCSF',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_fCSF.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_fCSF.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fWM',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_fWM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_fWM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSI',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_fGM.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_fGM.fig'),'fig');
close(gcf);
out = osp_plotSegmentationOverlay(MRSCont,'fGM',slice,slice,1,'T1w_rMRSI',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_seg_colorbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_seg_colorbar.fig'),'fig');
close(gcf);
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 0, 0, 1, 1,slice,slice);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_mask_brain.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_mask_brain.fig'),'fig');
close(gcf);
% Voxels Coreg
out = osp_plotCoregMRSI(MRSCont, 'T1w_rMRSI', 1, 0, 0, 0,slice,slice);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_9_mask.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_9_mask.fig'),'fig');
close(gcf);

%% Comparison with LCModel med TE
slice = 4;

out = osp_plotSpecAndLocMRSI(MRSCont,[9,21,4;26,21,4;19,34,4;16,11,4], 'T1w_rMRSIloc','OspreyFit','metab','Fit1DStack',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_Fit.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_Fit.fig'),'fig');
close(gcf);


% Metabolite maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA_Acetyl',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAA_Acetyl',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr_methyl',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCr_methyl',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho_methyl',slice,slice,1,10,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCho_methyl',slice,slice,1,10,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_cbar.fig'),'fig');
close(gcf);

% CRLB
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA_Acetyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAA_Acetyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tNAA_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCr_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCr_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCho_methyl',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_Osprey_tCho_cbar_CRLBs.fig'),'fig');
close(gcf);

%%
out = osp_plotSpecAndLocMRSI(MRSCont,[9,21,4;26,21,4;19,34,4;16,11,4], 'T1w_rMRSIloc','OspreyFit','metab','Fit1DStack',0,0,0,0,1);
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_Fit.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_Fit.fig'),'fig');
close(gcf);


% Metabolite maps
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAAAce',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tNAAAce',slice,slice,1,30,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCrCH3',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tCrCH3',slice,slice,1,16,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tChoCH3',slice,slice,1,10,0,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled','tChoCH3',slice,slice,1,10,0,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar.fig'),'fig');
close(gcf);

% CRLB
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAAAce',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tNAAAce',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCrCH3',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tCrCH3',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar_CRLBs.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tChoCH3',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_CRLBs.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'CRLBs','tChoCH3',slice,slice,1,15,1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar_CRLBs.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar_CRLBs.fig'),'fig');
close(gcf);

%% Diff maps
MRSCont.quantify.TissCorrWaterScaled_diff.tNAAAce =  OspreyQuantify.TissCorrWaterScaled.tNAA_Acetyl-MRSCont.quantify.TissCorrWaterScaled.tNAAAce; 
MRSCont.quantify.TissCorrWaterScaled_diff.tCrCH3 = OspreyQuantify.TissCorrWaterScaled.tCr_methyl - MRSCont.quantify.TissCorrWaterScaled.tCrCH3;
MRSCont.quantify.TissCorrWaterScaled_diff.tChoCH3 =  OspreyQuantify.TissCorrWaterScaled.tCho_methyl - MRSCont.quantify.TissCorrWaterScaled.tChoCH3;

% DIFF
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tNAAAce',3,3,3,[-15 15],1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_diff.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tNAAAce',3,3,3,[-15 15],1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tNAA_cbar_diff.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tCrCH3',3,3,3,[-10 10],1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_diff.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tCrCH3',3,3,3,[-10 10],1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCr_cbar_diff.fig'),'fig');
close(gcf);

out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tChoCH3',3,3,3,[-4 4],1,'T1w_rMRSIloc',0.8,0);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_diff.fig'),'fig');
close(gcf);
out = osp_plotMetabolitemapsOverlay(MRSCont,'TissCorrWaterScaled_diff','tChoCH3',3,3,3,[-4 4],1,'T1w_rMRSIloc',0.8,1);
set(gcf,'Renderer', 'painters');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar_diff.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_LCModel_tCho_cbar_diff.fig'),'fig');
close(gcf);
%% Let's create BA plots for the comarison
slice1 = 2;
slice2 = 4;
% tNAAAce, tCrCH3, tChoCH3
LCM.brain = MRSCont.MRSImask;  
LCM.tNAA = reshape(MRSCont.quantify.TissCorrWaterScaled.tNAAAce(:,:,slice1:slice2),1,[]);      
Osp.tNAA = reshape(OspreyQuantify.TissCorrWaterScaled.tNAA_Acetyl(:,:,slice1:slice2),1,[]);

LCM.tNAA(LCM.tNAA>30) = NaN;
Osp.tNAA(Osp.tNAA>30) = NaN;
LCM.tNAA(LCM.tNAA==0) = NaN;
Osp.tNAA(Osp.tNAA==0) = NaN;
removeOsp = isnan(Osp.tNAA);
removeLCM = isnan(LCM.tNAA);
removeZeroBoth = (Osp.tNAA == 0 & LCM.tNAA == 0);
LCM.tNAA(removeOsp | removeLCM | removeZeroBoth) = [];
Osp.tNAA(removeOsp | removeLCM | removeZeroBoth) = [];

R_matrix = corrcoef(LCM.tNAA, Osp.tNAA);       % Returns a 2x2 correlation matrix
r = R_matrix(1, 2);             % Extract the correlation coefficient between x and y
R_squared = r^2;                % For simple linear regression, R² is exactly r²


N = length(LCM.tNAA);
av = (LCM.tNAA+Osp.tNAA)/2;
dif = Osp.tNAA-LCM.tNAA;
meanBias = mean(dif);
sdBias = std(dif);
% Limits of Agreement (LoA)
upperLoA = meanBias + 1.96 * sdBias;
lowerLoA = meanBias - 1.96 * sdBias;

seBias = sdBias / sqrt(N);
seLoA  = sqrt(3 / N) * sdBias;

alpha = 0.05;
tCrit = tinv(1 - alpha/2, N - 1);    
biasCI = meanBias + [-1, 1] * tCrit * seBias;

percBias = dif ./ av * 100;
AvPercBias = mean(percBias);
StdPercBias = mean(percBias);

[wilc_p, wilc_h, wilc_stats] = signrank(LCM.tNAA, Osp.tNAA);


figure,
tiledlayout(1,3,'TileSpacing','compact')

nexttile
scatter(av, dif,'.');
yline(0,':');
yline(meanBias);
yline(biasCI(1),'--');
yline(biasCI(2),'--');
yl = ylim;
set(gca,'YLim',[-max(abs(yl)) max(abs(yl))],'TickDir','out')
text(20,25,[num2str(round(AvPercBias,1)), 'p = ', num2str(round(wilc_p,4))])
text(20,-25,['R2 = ' num2str(round(R_squared,2))])
axis('square');
xlabel('average')
ylabel('difference (Osprey-LCModel)')

LCM.tCr = reshape(MRSCont.quantify.TissCorrWaterScaled.tCrCH3(:,:,slice1:slice2),1,[]);      
Osp.tCr = reshape(OspreyQuantify.TissCorrWaterScaled.tCr_methyl(:,:,slice1:slice2),1,[]);

LCM.tCr(LCM.tCr>16) = NaN;
Osp.tCr(Osp.tCr>16) = NaN;
LCM.tCr(LCM.tCr==0) = NaN;
Osp.tCr(Osp.tCr==0) = NaN;
removeOsp = isnan(Osp.tCr);
removeLCM = isnan(LCM.tCr);
removeZeroBoth = (Osp.tCr == 0 & LCM.tCr == 0);
LCM.tCr(removeOsp | removeLCM | removeZeroBoth) = [];
Osp.tCr(removeOsp | removeLCM | removeZeroBoth) = [];

R_matrix = corrcoef(LCM.tCr, Osp.tCr);       % Returns a 2x2 correlation matrix
r = R_matrix(1, 2);             % Extract the correlation coefficient between x and y
R_squared = r^2;                % For simple linear regression, R² is exactly r²


N = length(LCM.tCr);
av = (LCM.tCr+Osp.tCr)/2;
dif = Osp.tCr-LCM.tCr;
meanBias = mean(dif);
sdBias = std(dif);
% Limits of Agreement (LoA)
upperLoA = meanBias + 1.96 * sdBias;
lowerLoA = meanBias - 1.96 * sdBias;

seBias = sdBias / sqrt(N);
seLoA  = sqrt(3 / N) * sdBias;

alpha = 0.05;
tCrit = tinv(1 - alpha/2, N - 1);    
biasCI = meanBias + [-1, 1] * tCrit * seBias;

percBias = dif ./ av * 100;
AvPercBias = mean(percBias);
StdPercBias = mean(percBias);

[wilc_p, wilc_h, wilc_stats] = signrank(LCM.tCr, Osp.tCr);


nexttile
scatter(av, dif,'.');
yline(0,':');
yline(meanBias);
yline(biasCI(1),'--');
yline(biasCI(2),'--');
yl = ylim;
set(gca,'YLim',[-max(abs(yl)) max(abs(yl))],'TickDir','out')
text(2,10,[num2str(round(AvPercBias,1)), 'p = ', num2str(round(wilc_p,4))])
text(2,-10,['R2 = ' num2str(round(R_squared,2))])
axis('square');
xlabel('average')
ylabel('difference (Osprey-LCModel)')


LCM.tCho = reshape(MRSCont.quantify.TissCorrWaterScaled.tChoCH3(:,:,slice1:slice2),1,[]);      
Osp.tCho = reshape(OspreyQuantify.TissCorrWaterScaled.tCho_methyl(:,:,slice1:slice2),1,[]);

LCM.tCho(LCM.tCho>10) = NaN;
Osp.tCho(Osp.tCho>10) = NaN;
LCM.tCho(LCM.tCho==0) = NaN;
Osp.tCho(Osp.tCho==0) = NaN;
removeOsp = isnan(Osp.tCho);
removeLCM = isnan(LCM.tCho);
removeZeroBoth = (Osp.tCho == 0 & LCM.tCho == 0);
LCM.tCho(removeOsp | removeLCM | removeZeroBoth) = [];
Osp.tCho(removeOsp | removeLCM | removeZeroBoth) = [];

R_matrix = corrcoef(LCM.tCho, Osp.tCho);       % Returns a 2x2 correlation matrix
r = R_matrix(1, 2);             % Extract the correlation coefficient between x and y
R_squared = r^2;                % For simple linear regression, R² is exactly r²


N = length(LCM.tCho);
av = (LCM.tCho+Osp.tCho)/2;
dif = Osp.tCho-LCM.tCho;
meanBias = mean(dif);
sdBias = std(dif);
% Limits of Agreement (LoA)
upperLoA = meanBias + 1.96 * sdBias;
lowerLoA = meanBias - 1.96 * sdBias;

seBias = sdBias / sqrt(N);
seLoA  = sqrt(3 / N) * sdBias;

alpha = 0.05;
tCrit = tinv(1 - alpha/2, N - 1);    
biasCI = meanBias + [-1, 1] * tCrit * seBias;

percBias = dif ./ av * 100;
AvPercBias = mean(percBias);
StdPercBias = mean(percBias);

[wilc_p, wilc_h, wilc_stats] = signrank(LCM.tCho, Osp.tCho);


nexttile
scatter(av, dif,'.');
yline(0,':');
yline(meanBias);
yline(biasCI(1),'--');
yline(biasCI(2),'--');
yl = ylim;
set(gca,'YLim',[-max(abs(yl)) max(abs(yl))],'TickDir','out')
text(7,4,[num2str(round(AvPercBias,1)), 'p = ', num2str(round(wilc_p,4))])
text(7,-4,['R2 = ' num2str(round(R_squared,2))])
axis('square');
xlabel('average')
ylabel('difference (Osprey-LCModel)')

set(gcf,'Renderer', 'painters');
set(gcf, 'units','normalized','outerposition',[0 0 1 0.66]);
saveas(gcf,fullfile(FigurePath,'SI_Comp_BA.pdf'),'pdf');
saveas(gcf,fullfile(FigurePath,'SI_Comp_BA.fig'),'fig');

