% This script automatically runs the analysis requested during the revision of the manuscript 'Fully automated open-source
% analysis and interactive visualization of magnetic resonance spectroscopic imaging (MRSI) data in Osprey-MRSI'
% by Zollner et al. 2026.
% 
%   PREREQUISITS:
%   Osprey MRSI Matlab path (https://github.com/HJZollner/osprey-mrsi)
%   All toolboxes required to run Osprey
%   (https://schorschinho.github.io/osprey/getting-started.html#system-requirements)
%   
%   Matlab Parallel Computing Toolbox to accelerate the modeling. If not available 
%   you have to change opts.MRSI.LCM.parallelComputing = 1; to 0 in all job
%   files.
%
%
%   USAGE:
%       [MRSCont] = OspreyMRSI(jobFile,overwrite,stopAfterProcess);
%
%   INPUTS:
%       jobFile     = File containing a correct Osprey job definition.
%                     Accepted file formats are .m and .csv.
%       overwrite   = flag to overwrite outputs '11' overwrites the
%                     derivatives. '00' envokes a interactive dialog
%       stopAfterProcess = terminates the Osprey-MRSI workflow after the
%                       processing step
%
%   OUTPUTS:
%       MRSCont     = Osprey MRS data container.
%
%   AUTHOR:
%       Dr. Helge Zollner (Johns Hopkins University, 2025-03-06)
%       hzoelln2@jhmi.edu
%
%
%   HISTORY:
%       2026-03-06: First version of the code.

assert(exist('OspreyMRSI')>0,'Please ensure that the osprey-mrsi folder (and subfolders) have been added to the MATLAB path')
assert(strlength(which((fullfile('exampledata','mrsi','GE','TE_30_phantom_acr','jobMRSI_TE_30_in_vitro_P_NII_ax.m'))))>0, 'Please ensure that the example data has been extracted to the "exampledata/mrsi" subfolder')

%% Brain and Lipid Mask Analysis
% Here we investigate the impact of different thresholds for the brain and
% lipid masks using the high resolution long TE scan.

MRSCont = OspreyJob(which(fullfile('exampledata','mrsi','Philips','TE_70','jobMRSI_TE_70_SPARSDAT_MaskTest.m')),0,'11');
MRSCont = OspreyLoad(MRSCont);
MRSCont = OspreyCoreg(MRSCont);

if isempty(MRSCont.opts.MRSI.outerMask.x)   
    % If no mask is defined we define it here
    if isempty(MRSCont.opts.MRSI.outerMask.x)
        MRSCont.opts.MRSI.outerMask.x = [1,MRSCont.raw{1}.nXvoxels];
    end
    if isempty(MRSCont.opts.MRSI.outerMask.y)
        MRSCont.opts.MRSI.outerMask.y = [1,MRSCont.raw{1}.nYvoxels];
    end
    if isempty(MRSCont.opts.MRSI.outerMask.z)
        MRSCont.opts.MRSI.outerMask.z = [1,MRSCont.raw{1}.nZvoxels];
    end
    
    % Start interactive MRSI masking session 
    if  MRSCont.opts.MRSI.outerMask.Interactive
        out = osp_plotInteractiveMRSIMask(MRSCont, 'T1w_rMRSI');
        uiwait(out); 
        load(fullfile(MRSCont.outputFolder,MRSCont.outputFile))
    end
end

tempMRSCont = MRSCont;
MRSCont = OspreySeg(MRSCont);

brainMaskThresh = {0.05, 0.1, 0.15, 0.2,0.25, 0.35, 0.4, 0.45, 0.5, 0.55};
brainMaskThreshString = {'005', '01', '015','02', '025', '035', '04', '045', '05', '055'};

for bb = 1 : length(brainMaskThresh)
    MRSCont = tempMRSCont;
    copyfile(MRSCont.outputFolder, strrep(MRSCont.outputFolder,'03',brainMaskThreshString{bb}));
    MRSCont.outputFolder = strrep(MRSCont.outputFolder,'03',brainMaskThreshString{bb});
    MRSCont.opts.MRSI.threshBrain = brainMaskThresh{bb};
    MRSCont = OspreySeg(MRSCont);
end


lipidMaskThresh = {0.025, 0.05, 0.075, 0.125, 0.15, 0.175};
lipidMaskThreshString = {'0025', '005', '0075', '0125', '015', '0175'};

for ll = 1 : length(lipidMaskThresh)
    MRSCont = tempMRSCont;
    name = strrep(MRSCont.outputFolder,'03',lipidMaskThreshString{ll});
    name = strrep(name,'brain','lipid');
    copyfile(MRSCont.outputFolder, name);
    MRSCont.outputFolder = name;
    MRSCont.opts.MRSI.threshLipid = lipidMaskThresh{ll};
    MRSCont = OspreySeg(MRSCont);
end

MRSCont = tempMRSCont;
name = strrep(MRSCont.outputFolder,'03','01');
name = strrep(name,'brain','lipid');
copyfile(MRSCont.outputFolder, name);

% Create difference images for brain mask
spm('defaults', 'fmri');
spm_jobman('initcfg');

% Define paths
ground_truth_img = which(fullfile('derivativesMask','brain','03','SegMaps','brain.nii.gz'));


% List of test images
test_imgs = {
    which(fullfile('derivativesMask','brain','005','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','01','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','015','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','02','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','025','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','03','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','035','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','04','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','045','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','05','SegMaps','brain.nii.gz')),
    which(fullfile('derivativesMask','brain','055','SegMaps','brain.nii.gz'))

};

gunzip(ground_truth_img);
ground_truth_img = strrep(ground_truth_img,'.gz','');

matlabbatch = {};
for i = 1:length(test_imgs)
    gunzip(test_imgs{i});
    test_imgs{i} = strrep(test_imgs{i},'.gz','');
    [~, name] = fileparts(test_imgs{i});
    
    output_dir       = strrep(test_imgs{i},'brain.nii','');

    matlabbatch{i}.spm.util.imcalc.input = {
        [ground_truth_img, ',1']
        [test_imgs{i}, ',1']
    };
    matlabbatch{i}.spm.util.imcalc.output              = ['diff_' name '.nii'];
    matlabbatch{i}.spm.util.imcalc.outdir               = {output_dir};
    matlabbatch{i}.spm.util.imcalc.expression           = 'i1 - i2';
    matlabbatch{i}.spm.util.imcalc.var                  = struct('name', {}, 'value', {});
    matlabbatch{i}.spm.util.imcalc.options.dmtx         = 0;
    matlabbatch{i}.spm.util.imcalc.options.mask          = 0;
    matlabbatch{i}.spm.util.imcalc.options.interp        = 1;
    matlabbatch{i}.spm.util.imcalc.options.dtype         = 16;
    
    fprintf('Queued: %s\n', test_imgs{i});
end

% Run all at once
spm_jobman('run', matlabbatch);
fprintf('Done. %d difference maps saved to: %s\n', length(test_imgs), output_dir);

% Create difference images for lipid mask
spm('defaults', 'fmri');
spm_jobman('initcfg');

% Define paths
ground_truth_img = which(fullfile('derivativesMask','lipid','01','SegMaps','lip.nii.gz'));


% List of test images
test_imgs = {
    which(fullfile('derivativesMask','lipid','0025','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','005','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','0075','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','01','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','0125','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','015','SegMaps','lip.nii.gz')),
    which(fullfile('derivativesMask','lipid','0175','SegMaps','lip.nii.gz'))
};

gunzip(ground_truth_img);
ground_truth_img = strrep(ground_truth_img,'.gz','');

matlabbatch = {};
for i = 1:length(test_imgs)
    gunzip(test_imgs{i});
    test_imgs{i} = strrep(test_imgs{i},'.gz','');
    [~, name] = fileparts(test_imgs{i});
    
    output_dir       = strrep(test_imgs{i},'lip.nii','');

    matlabbatch{i}.spm.util.imcalc.input = {
        [ground_truth_img, ',1']
        [test_imgs{i}, ',1']
    };
    matlabbatch{i}.spm.util.imcalc.output              = ['diff_' name '.nii'];
    matlabbatch{i}.spm.util.imcalc.outdir               = {output_dir};
    matlabbatch{i}.spm.util.imcalc.expression           = 'i1 - i2';
    matlabbatch{i}.spm.util.imcalc.var                  = struct('name', {}, 'value', {});
    matlabbatch{i}.spm.util.imcalc.options.dmtx         = 0;
    matlabbatch{i}.spm.util.imcalc.options.mask          = 0;
    matlabbatch{i}.spm.util.imcalc.options.interp        = 1;
    matlabbatch{i}.spm.util.imcalc.options.dtype         = 16;
    
    fprintf('Queued: %s\n', test_imgs{i});
end

% Run all at once
spm_jobman('run', matlabbatch);
fprintf('Done. %d difference maps saved to: %s\n', length(test_imgs), output_dir);


% MRSCont  = tempMRSCont; 
% MRSCont.opts.MRSI.NuisanceRemoval.lipid.type = 'none';
% MRSContProc = MRSCont;

% lipMask = flip(flip(squeeze(MRSCont.seg.tissue.lip(1,:,:,:)),1),3);
% [row, col, z] = ind2sub(size(lipMask), find(lipMask));
% 
% for vox = 1 : length(col)
% 
%     spec_matrix(:,vox) = MRSContProc.processed.AFID{1}.specs(:,row(vox),col(vox),z(vox));
% end
% 
% figure
% hold on
% plot(MRSContProc.processed.AFID{1}.ppm,real(mean(spec_matrix,2)));
% set(gca,'XDir','reverse','XLim',[0,3.5])
%% Run seprate slice for visualization of phantom data
MRSCont = OspreyJob(which(fullfile('exampledata','mrsi','Philips','TE_15_braino_phantom','jobMRSI_TE_15_in_vitro_SPARSDAT.m')),0,'11');
MRSCont = OspreyLoad(MRSCont);
MRSCont = OspreyCoreg(MRSCont);
