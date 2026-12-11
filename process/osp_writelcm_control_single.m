function controlFile=osp_writelcm_control_single(in,nameData,nameWater,LCMparam, outputFolder);
%% [MRSCont] = osp_writelcm_control_single(in,name,LCMparam)
%   This function creates a LCModel compatible .control file which can be used
%   for LCModel batch processing. 
%
%   USAGE:
%       RF=osp_writelcm_control(in,name,LCMparam);
%
%   INPUTS:
%       in          = Osprey MRS data container.
%       kk          =  Index for the kk-th dataset (optional. Default = 1)
%       which       = String for the spectrum to plot (optional)
%                   OPTIONS:    'off' (default)
%                               'diff1'
%                               'diff2'
%                               'sum'
%      LCMparam     = struct with the control file parameters this struct created
%                     by the LCMcontrol.m script included in the Osprey process folder
%                       
%
%   OUTPUTS:
%       RF          = control output.
%
%   AUTHORS:
%       Dr. Helge Zoellner (Johns Hopkins University, 2020-01-16)
%       hzoelln2@jhmi.edu
%   
%   CREDITS:    
%       This code is based on numerous functions from the FID-A toolbox by
%       Dr. Jamie Near (McGill University)
%       https://github.com/CIC-methods/FID-A
%       Simpson et al., Magn Reson Med 77:23-33 (2017)
%
%   HISTORY:
%       2020-02-11: First version of the code.

RF = LCMparam;   

saveDestination = fullfile(outputFolder, 'LCModelControlFiles');
if ~exist(saveDestination,'dir')
    mkdir(saveDestination);
end

% Create a control file with the same name as the water-suppressed file.
[~,rawFilename,~]       = fileparts(nameData);

controlFile = fullfile(saveDestination, [rawFilename, '.control']);
% Create the LCModel output filenames (coord, print, ps, table, csv)
% Since the names are identical (and only the extension will vary), create
% the string without extension.
outputFilesCommon = fullfile(outputFolder, 'LCMoutput', rawFilename);

% For batch analysis, get the last two sub-folders (e.g. site and
% subject)
if ~isempty(nameWater)
    selectedWaterRef = nameWater;
end

if isempty(nameWater)
    LCMparam.DOWS = 'F';
end

% Add the necessary parameters
LCMparam = osp_editControlParameters(LCMparam, 'hzpppm', sprintf('%2.6e', in.txfrq/1e6));
LCMparam = osp_editControlParameters(LCMparam, 'deltat', sprintf('%2.6e', in.dwelltime));
LCMparam = osp_editControlParameters(LCMparam, 'nunfil', sprintf('%i', in.sz(1)));
if isfield(LCMparam, 'chcomb')
    LCMparam = osp_editControlParameters(LCMparam, 'ncombi', sprintf('%i', length(LCMparam.chcomb)));
end
if isfield(LCMparam, 'chomit')
    LCMparam = osp_editControlParameters(LCMparam, 'nomit', sprintf('%i', length(LCMparam.chomit)));
end


LCMparam = osp_editControlParameters(LCMparam, 'title', ['''' rawFilename '''']);
LCMparam = osp_editControlParameters(LCMparam, 'filraw', ['''' nameData '''']);     % path to the .RAW file produced previously
LCMparam = osp_editControlParameters(LCMparam, 'filps',  ['''' strcat(outputFilesCommon, '.ps') '''']);
LCMparam = osp_editControlParameters(LCMparam, 'filtab', ['''' strcat(outputFilesCommon, '.table') '''']);
LCMparam = osp_editControlParameters(LCMparam, 'filcsv', ['''' strcat(outputFilesCommon, '.csv') '''']);
LCMparam = osp_editControlParameters(LCMparam, 'filcoo', ['''' strcat(outputFilesCommon, '.coord') '''']);
LCMparam = osp_editControlParameters(LCMparam, 'filpri', ['''' strcat(outputFilesCommon, '.print') '''']);

if ~isempty(nameWater)
    LCMparam = osp_editControlParameters(LCMparam, 'filh2o',  ['''' selectedWaterRef '''']);
end    

%write to txt file
fid=fopen(fullfile(saveDestination,[rawFilename '.control']),'w+');
fprintf(fid,' $LCMODL');
% Create list of fieldnames and loop over them
allFields = fieldnames(LCMparam);
for ff = 1:length(allFields)
    % If the value is a cell, we need to loop over the elements
    if iscell(LCMparam.(allFields{ff}))
        for cc = 1:length(LCMparam.(allFields{ff}))
            fprintf(fid, '\n %s = %s', [allFields{ff} '(' num2str(cc) ')'], LCMparam.(allFields{ff}){cc});
        end
    else
        if ~contains(allFields{ff},'gap')
            % If the value is simply a string, we can just write it.
            fprintf(fid, '\n %s = %s', allFields{ff}, LCMparam.(allFields{ff}));
        else
            fprintf(fid, '\n %s(%s,%s) = %s', allFields{ff}(1:end-2),allFields{ff}(end-1),allFields{ff}(end), LCMparam.(allFields{ff}));
        end
    end
end
fprintf(fid,'\n $END');
fclose(fid);
