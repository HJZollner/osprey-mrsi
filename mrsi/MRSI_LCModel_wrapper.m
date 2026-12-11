function [MRSCont] = MRSI_LCModel_wrapper(MRSCont, LCModelControlFile, BasisSetFile, MetabSpecName, parallel_flag)
%% MRSI_LCModel_wrapper(MRSCont, LCModelControlFile, BasisSetFile, MetabSpecName, parallel_flag)
%   Performs MRSI modeling using the generalized LCModel binaries
%
%   USAGE:
%       MRSCont = MRSI_LCModel_wrapper(MRSCont, LCModelControlFile, BasisSetFile, MetabSpecName, parallel_flag)
%
%   INPUTS:
%       MRSCont  = Osprey data container.
%       LCModelControlFile = Path to LCModelControlFile
%       BasisSetFile = Path to LCModel Basisset file
%       MetabSpecName = Name of the metaoblite spectum to model
%       parallel_flag = perfom parallel computing (toolbox required)
%
%
%   OUTPUTS:
%       MRSCont  = Osprey data container.
%
%
%   AUTHOR:
%       Helge Zöllner (Johns Hopkins University, 2026-11-17)
%       hzoelln2@jhmi.edu
%
%   HISTORY:
%       2026-11-17: First version of the code.
%% Preparations

% Get the MRSI mask from MRS container or set it to all ones
if isfield(MRSCont,'MRSImask')
    mask = MRSCont.MRSImask;
else
    mask = ones(MRSCont.processed.(MetabSpecName){1}.nXvoxels,MRSCont.processed.(MetabSpecName){1}.nYvoxels,MRSCont.processed.(MetabSpecName){1}.nZvoxels);
end

% Set runtime to zero and get the output folders
MRSCont.runtime.Fit = 0;
outputFolder = MRSCont.outputFolder;
outputFile      = MRSCont.outputFile;
if ~exist(outputFolder,'dir')
    mkdir(outputFolder);
end

% Shutdown any old parallel sessions 
if parallel_flag
    poolobj = gcp('nocreate');
    if ~isempty(poolobj)
        delete(poolobj); % Shut down and delete the parallel pool if it exists
        disp('Old parallel pool shut down successfully.');
    end
    p = parpool(); % Start parpool once per session
end

%% LCModel preparations
% Find the path to LCModel binary if no custom path has been provided
    if ~isfield(MRSCont.opts.fit, 'customLCModelBinary') 

        % Assemble path according to system architecture
        pathLCModelBinaryStruct = osp_platform('lcmodel');
        pathLCModelBinary = fullfile(MRSCont.ospFolder, 'libraries', 'LCModel',pathLCModelBinaryStruct.os,pathLCModelBinaryStruct.osver,['LCModel_' pathLCModelBinaryStruct.os,'_',pathLCModelBinaryStruct.osver]);
        switch  pathLCModelBinaryStruct.os
            case 'macos'
                bin = 'lcmodel';
            case 'unix'
                bin = 'lcmodel';
            case 'win'
                bin = 'LCModel.exe';
        end

        pathLCModelBinaryFile = fullfile(pathLCModelBinary, bin);

        if ~exist(pathLCModelBinaryFile,'file') %Unzip binary
            unzip([pathLCModelBinaryFile '.zip'], [pathLCModelBinary filesep]);
        end

        if ~exist(pathLCModelBinaryFile,'file') %Binary is still missing
            error('ERROR: No LCModel binary found.  Aborting!!');
        else
            if ~(ismcc || isdeployed)
                addpath(which('libraries/LCModel'));
            end
        end

    else

        % If custom path has been provided, check that it is valid and the binary
        % exists
        pathLCModelBinaryFile = MRSCont.opts.fit.customLCModelBinary;
        if ~exist(pathLCModelBinaryFile,'file') %Binary is still missing
            error('ERROR: Custom LCModel binary path is not a valid file.  Aborting!!');
        else
            if ~(ismcc || isdeployed)
                addpath(which('libraries/LCModel'));
            end
        end

    end

    % check that the binary can in fact be executed
    [~,attribs] = fileattrib(pathLCModelBinaryFile);

    if (~isnan(attribs.UserExecute) && ~attribs.UserExecute)
        disp('LCModel binary is not executable; attempting to correct')
        try
            fileattrib(pathLCModelBinaryFile,'+x','u')
            % this might fail on certain platforms, certain filesystems, or with unexpected ownership
        catch
            disp('...sadly, that did not work.')
        end
    end


te = num2str(floor(MRSCont.raw{1}.te));
Bo = MRSCont.raw{1}.Bo;
if (Bo >= 2.8 && Bo < 3.1)
    Bo = '3T';
else if(Bo >= 6.9 && Bo < 7.1)       
    Bo = '7T';
    else
        Bo = '1-5T';
    end
end

% If a basis set file is supplied, use it.
% We need to determine whether the basis set is already
% provided in .BASIS format, or whether it is supplied in
% Osprey format (.mat), in which case we'll convert it.
[path, ~, exten] = fileparts(BasisSetFile);
if strcmpi(exten,'.mat')
    % If it has the .mat extension, convert from Osprey format
    % to LCModel format (.basis)
    basisSet = load(BasisSetFile{1});
    basisSet = basisSet.BASIS;
    % Add basis spectra (if they were removed to reduce the file size)
    if ~isfield(basisSet,'specs')
        [basisSet] = osp_recalculate_basis_specs(basisSet);
    end
    if MRSCont.flags.isMEGA
        MetabSpecName = ['mega' MetabSpecName];
    end
    [~]      = io_writelcmBASIS(basisSet,[path filesep Bo '_' MetabSpecName '_' MRSCont.vendor '_' te 'ms_noMM_A.BASIS'], MRSCont.vendor, MetabSpecName, 1);
    basisSetFile = [path filesep Bo '_' MetabSpecName '_' MRSCont.vendor '_' te 'ms_noMM_A.BASIS'];
    % Save the newly generated .basis file back into the
    % container.
     if MRSCont.flags.isMEGA
        switch MRSCont.opts.editTarget{1}
            case 'GABA'
                if strcmp(MRSCont.opts.fit.coMM3,'1to1GABA')
                    MRSCont.opts.fit.CrFactor = 1;
                    basisSetDiff1 = basisSet;
                    basisSetDiff1.fids = basisSetDiff1.fids(:,:,3);
                    basisSetDiff1.specs = basisSetDiff1.specs(:,:,3);
                    basisSetOff = basisSet;
                    basisSetOff.fids = basisSetOff.fids(:,:,1);
                    basisSetOff.specs = basisSetOff.specs(:,:,1);
                    [basisSetDiff1] = osp_addDiffMMPeaks(basisSetDiff1,basisSetOff,MRSCont.opts.fit);
                    basisSet.fids(:,:,3)=basisSetDiff1.fids;
                    basisSet.specs(:,:,3)=basisSetDiff1.specs;
                end
        end
        [~]      = io_writelcmBASIS(basisSet,[path filesep Bo '_' MetabSpecName '_' MRSCont.vendor '_' te 'ms_noMM_diff1.BASIS'], MRSCont.vendor, MetabSpecName, 3);
        basisSetFile = [path filesep Bo '_' MetabSpecName '_' MRSCont.vendor '_' te 'ms_noMM_diff1.BASIS'];
    end
elseif strcmpi(exten, '.basis')
    % If it has the .basis extension, no conversion is necessary
    if (~isa(MRSCont.opts.fit.basisSetFile,'cell'))
        MRSCont.opts.fit.basisSetFile={MRSCont.opts.fit.basisSetFile};
    end 
else
    error('For LCModel fitting, please explicitly specify a .BASIS or .MAT file in the job file (opts.fit.basisSetFile = ''FILE'').');
end

metabsToInclude = fit_createMetabList(MRSCont.opts.MRSI.LCM.includeMetabs);
metabsInBasis   = fit_readLCMBasisSetMetabs(basisSetFile);

% Loop over metabolites in the basis set
    chOmitList = cell([]);
        for qq = 1:length(metabsInBasis)
            % Take current name
            currentName = metabsInBasis{qq};
            % Locate it in the list
            idx         = find(ismember(fieldnames(metabsToInclude),currentName));
            if ~isempty(idx)
                % If it's a match, check whether it should be included
                if metabsToInclude.(currentName) == 1
                    % This is indicated to be included - do not add
                    % a chomit entry for this metabolite
                else
                    % This is not indicated to be included - add
                    % a chomit entry for this metabolite!
                    chOmitList{end+1} = ['''' currentName ''''];
                end
            else
                % If the name of this metabolite is *not* in the
                % list of metabolites to include, this can mean two
                % things:

                % 1) It just has a different name - check against
                % the list of validated metabolites to see if we
                % can find an equivalent name (and then
                % double-check if we want to include it)
                listValidMetNames   = listValidBasisFunctionNames('mets');
                listValidMMNames    = listValidBasisFunctionNames('mm');
                jointList           = horzcat(listValidMetNames, listValidMMNames);
                
                % Slightly convoluted way of finding the index that
                % has a match
                idx_match = find(cellfun(@(c) any(strcmp(c, currentName)), jointList));
                if ~isempty(idx_match)
                    % In this case, we have found the metabolite in
                    % a valid list, but not as the preferred choice
                    % in Osprey (e.g., if the metabolite is named
                    % Ins, but Osprey prefers mI).
                    % In this case, do not add the metabolite to
                    % chomit
                    fprintf("INFO: %s found in the basis set, although Osprey prefers the convention %s - consider renaming in your basis set.\n", currentName, jointList{idx_match}{1});
                    
                else
                    % 2) It does not show up under *any* name - in this
                    % case, let's create a chomit entry, and feed back
                    % a line to the console
                    fprintf("INFO: %s found in the basis set, but not recognized as a valid metabolite. Will be added to chomit list and therefore excluded from fit. If you need it badly, add it to listValidBasisFunctionNames.m!\n", currentName);
                    chOmitList{end+1} = ['''' currentName ''''];
                end
            end
            
        end
        % MM and Lipids may not be part of the basis set file but
        % still be ignored
        MMList = {'MM09','MM12','MM14','MM17','MM20','MM22','MM27','MM30','MM32','Lip09','Lip20',...
            'MM37','MM38','MM40','MM42'};
        if ~metabsToInclude.Lip13
            MMList{end+1} = 'Lip13a';
            MMList{end+1} = 'Lip13b';
        end
        for qq = 1:length(MMList)
            % Take current name
            currentName = MMList{qq};
            % Locate it in the list
            idx         = find(ismember(fieldnames(metabsToInclude),currentName));
            if ~isempty(idx)
                % If it's a match, check whether it should be included
                if metabsToInclude.(currentName) == 1
                else
                    chOmitList{end+1} = ['''' currentName ''''];
                end
            else
                chOmitList{end+1} = ['''' currentName ''''];
            end
            
        end

% Read in the user-supplied control file (if there is one)
            if ~isempty(LCModelControlFile)
                % Load all control parameters
                LCMparam = osp_readlcm_control(LCModelControlFile);
                
                % Make some changes to the control file that will apply to
                % ALL control files
                LCMparam = osp_editControlParameters(LCMparam, 'lprint', '6');
                LCMparam = osp_editControlParameters(LCMparam, 'lcoord', '9');
                LCMparam = osp_editControlParameters(LCMparam, 'ltable', '7');
                LCMparam = osp_editControlParameters(LCMparam, 'lcsv', '11');
                LCMparam = osp_editControlParameters(LCMparam, 'neach', '99');
                if ~metabsToInclude.NAAAce
                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''Glc+Glyco'''}); 
                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '7');
                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM20 @ 2.08 +- .005 FWHM= .15 < .18 +- .01 AMP= 1.33 @ 2.25 FWHM= .2 AMP= .33 @ 1.95 FWHM= .15 AMP= .33 @ 3.0 FWHM= .2 AMP= .4''',...
                                                                              '''MM31 @ 3.11 +- .03 FWHM= .1398 < .17 +- .02 AMP= .46''',...
                                                                              '''MM37 @ 3.67 +- .03 FWHM= .2619 < .27 +- .02 AMP= 2.67''',...
                                                                              '''MM38 @ 3.8 +- .03 FWHM= .0926 < .17 +- .02 AMP= .29''',...
                                                                              '''MM40 @ 3.96 +- .03 FWHM= .2928 < .30 +- .02 AMP= 4.2''',...
                                                                              '''Lip20 @ 2.04 +- .005 FWHM= .15 < .20 +- .025 AMP= 1.33 @ 2.25 FWHM= .15 AMP= .67 @ 2.8 FWHM= .2 AMP= .87''',...
                                                                              '''-CrCH2 @ 3.93 +- 0. FWHM= -9. < 0. +- 0. AMP= -2.'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nratio', '11');
                    LCMparam = osp_editControlParameters(LCMparam, 'chrato', {'''CrCH2/totCr = 0.1 +- 0.1''',...
                                                                               '''NAAG/NAA = 0.15 +- 0.15''',...
                                                                               '''MM20/totNAA = 0.5 +- 3''',...
                                                                               '''MM31/totNAA = 0.34 +- 0.277''',...
                                                                               '''MM37/totNAA = 2.0 +- 0.8''',...
                                                                               '''MM38/totNAA = 0.21 +- 0.08''',...
                                                                               '''MM40/totNAA = 3.15 +- 1.25''',...
                                                                               '''Asp/Big3 = 0.05 +- 0.05''',...
                                                                               '''GABA/Big3 = 0.04 +- 0.04''',...
                                                                               '''sI/Big3 = 0.02 +- 0.02''',...
                                                                               '''Tau/Big3 = 0.04 +- 0.06'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nkeep', '1');
                    LCMparam = osp_editControlParameters(LCMparam, 'chkeep', {'''Lip20''','''sI''','''-CrCH2'''});
                    comboNames =  {'tNAA','tCho','tCr','Glx'};
                else
                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''GPCCH3+PChCH3''','''CrCH3+PCrCH3''','''CrCH2p+PCrCH2''','''NAAAce+NAAGAc''','''Glu+Gln'''}); 
                    LCMparam = osp_editControlParameters(LCMparam, 'chuse1', {'''GPCCH3''','''CrCH3''','''CrCH2''','''NAAAce''','''Glu''','''mI'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '0');
                    LCMparam = osp_editControlParameters(LCMparam, 'wsmet', '''CrCH3''');
                    comboNames =  {'GPCCH3+PChCH3','CrCH3+PCrCH3','CrCH2p+PCrCH2','NAAAce+NAAGAc'};
                end
                % Augment list of metabolites to omit
                if isfield(LCMparam, 'chomit')
                    chOmitList{1} = unique(horzcat(chOmitList{1}, LCMparam.chomit));
                end
                % Add NRATIO parameter if chrato is specified
                if isfield(LCMparam, 'chrato')
                    LCMparam = osp_editControlParameters(LCMparam, 'nratio', num2str(length(LCMparam.chrato)));
                end
                LCMparam = osp_editControlParameters(LCMparam, 'chomit', chOmitList);
                LCMparam = osp_editControlParameters(LCMparam, 'filraw', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filtab', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filps', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filcsv', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filcoo', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filbas', ['''' basisSetFile '''']);
                LCMparam = osp_editControlParameters(LCMparam, 'savdir', '');
                LCMparam = osp_editControlParameters(LCMparam, 'lcsi_sav_1', '');
                LCMparam = osp_editControlParameters(LCMparam, 'lcsi_sav_2', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filcsi_sav_1', '');
                LCMparam = osp_editControlParameters(LCMparam, 'filcsi_sav_2', '');
                LCMparam = osp_editControlParameters(LCMparam, 'ndslic', '');
                LCMparam = osp_editControlParameters(LCMparam, 'ndrows', '');
                LCMparam = osp_editControlParameters(LCMparam, 'ndcols', '');
                LCMparam = osp_editControlParameters(LCMparam, 'islice', '');
                LCMparam = osp_editControlParameters(LCMparam, 'irowst', '');
                LCMparam = osp_editControlParameters(LCMparam, 'irowen', '');
                LCMparam = osp_editControlParameters(LCMparam, 'icolst', '');
                LCMparam = osp_editControlParameters(LCMparam, 'icolen', '');
                
                % Add water-scaling-related flags only if water reference
                % data has been provided
                if MRSCont.flags.hasRef || MRSCont.flags.hasWater
                    LCMparam = osp_editControlParameters(LCMparam, 'dows', 'T');
                    LCMparam = osp_editControlParameters(LCMparam, 'atth2o', '1.0');
                    LCMparam = osp_editControlParameters(LCMparam, 'attmet', '1.0');
                    LCMparam = osp_editControlParameters(LCMparam, 'wconc', '55556');
                    LCMparam = osp_editControlParameters(LCMparam, 'doecc', 'F');
                end                              
            
        else
            
            % If the field does not exist, write default control parameters
                
                LCMparam = [];
                LCMparam = osp_editControlParameters(LCMparam, 'srcraw', ['''' MRSCont.files{1} '''']);
                LCMparam = osp_editControlParameters(LCMparam, 'lprint', '6');
                LCMparam = osp_editControlParameters(LCMparam, 'lcoord', '9');
                LCMparam = osp_editControlParameters(LCMparam, 'ltable', '7');
                LCMparam = osp_editControlParameters(LCMparam, 'lcsv', '11');
                LCMparam = osp_editControlParameters(LCMparam, 'key', '210387309');
                LCMparam = osp_editControlParameters(LCMparam, 'owner', '''Osprey processed spectra''');
                LCMparam = osp_editControlParameters(LCMparam, 'filbas', ['''' basisSetFile '''']);
                LCMparam = osp_editControlParameters(LCMparam, 'dkntmn', '0.15');
                LCMparam = osp_editControlParameters(LCMparam, 'neach', '99');
                LCMparam = osp_editControlParameters(LCMparam, 'wdline', '0');               
                if ~metabsToInclude.NAAAce
                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''Glc+Glyco'''}); 
                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '7');
                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM20 @ 2.08 +- .005 FWHM= .15 < .18 +- .01 AMP= 1.33 @ 2.25 FWHM= .2 AMP= .33 @ 1.95 FWHM= .15 AMP= .33 @ 3.0 FWHM= .2 AMP= .4''',...
                                                                              '''MM31 @ 3.11 +- .03 FWHM= .1398 < .17 +- .02 AMP= .46''',...
                                                                              '''MM37 @ 3.67 +- .03 FWHM= .2619 < .27 +- .02 AMP= 2.67''',...
                                                                              '''MM38 @ 3.8 +- .03 FWHM= .0926 < .17 +- .02 AMP= .29''',...
                                                                              '''MM40 @ 3.96 +- .03 FWHM= .2928 < .30 +- .02 AMP= 4.2''',...
                                                                              '''Lip20 @ 2.04 +- .005 FWHM= .15 < .20 +- .025 AMP= 1.33 @ 2.25 FWHM= .15 AMP= .67 @ 2.8 FWHM= .2 AMP= .87''',...
                                                                              '''-CrCH2 @ 3.93 +- 0. FWHM= -9. < 0. +- 0. AMP= -2.'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nratio', '11');
                    LCMparam = osp_editControlParameters(LCMparam, 'chrato', {'''CrCH2/totCr = 0.1 +- 0.1''',...
                                                                               '''NAAG/NAA = 0.15 +- 0.15''',...
                                                                               '''MM20/totNAA = 0.5 +- 3''',...
                                                                               '''MM31/totNAA = 0.34 +- 0.277''',...
                                                                               '''MM37/totNAA = 2.0 +- 0.8''',...
                                                                               '''MM38/totNAA = 0.21 +- 0.08''',...
                                                                               '''MM40/totNAA = 3.15 +- 1.25''',...
                                                                               '''Asp/Big3 = 0.05 +- 0.05''',...
                                                                               '''GABA/Big3 = 0.04 +- 0.04''',...
                                                                               '''sI/Big3 = 0.02 +- 0.02''',...
                                                                               '''Tau/Big3 = 0.04 +- 0.06'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nkeep', '1');
                    LCMparam = osp_editControlParameters(LCMparam, 'chkeep', {'''Lip20''','''sI''','''-CrCH2'''});
                    comboNames =  {'tNAA','tCho','tCr','Glx'};
                else
                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''GPCCH3+PChCH3''','''CrCH3+PCrCH3''','''CrCH2p+PCrCH2''','''NAAAce+NAAGAc''','''Glu+Gln'''}); 
                    LCMparam = osp_editControlParameters(LCMparam, 'chuse1', {'''GPCCH3''','''CrCH3''','''CrCH2p''','''NAAAce''','''Glu''','''mI'''});
                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '0');
                    LCMparam = osp_editControlParameters(LCMparam, 'wsmet', '''CrCH3''');
                    comboNames =  {'GPCCH3+PChCH3','CrCH3+PCrCH3','CrCH2p+PCrCH2','NAAAce+NAAGAc'};
                end
                LCMparam = osp_editControlParameters(LCMparam, 'chomit', chOmitList);
                LCMparam = osp_editControlParameters(LCMparam, 'namrel', '''Cr+PCr''');
                LCMparam = osp_editControlParameters(LCMparam, 'ppmst',  ['' sprintf('%4.2f', MRSCont.opts.fit.range(2)) '']);
                LCMparam = osp_editControlParameters(LCMparam, 'ppmend', ['' sprintf('%4.2f', MRSCont.opts.fit.range(1)) '']);
                if isfield(MRSCont.opts.fit, 'GAP') && isfield(MRSCont.opts.fit.GAP, 'A')
                    if ~isempty(MRSCont.opts.fit.GAP.A)
                        LCMparam = osp_editControlParameters(LCMparam, 'ppmgap11',  ['' sprintf('%4.2f', MRSCont.opts.fit.GAP.A(2)) '']);
                        LCMparam = osp_editControlParameters(LCMparam, 'ppmgap21', ['' sprintf('%4.2f', MRSCont.opts.fit.GAP.A(1)) '']);
                    end
                end
                
                % Add water-scaling-related flags only if water reference
                % data has been provided
                if MRSCont.flags.hasRef || MRSCont.flags.hasWater
                    LCMparam = osp_editControlParameters(LCMparam, 'dows', 'T');
                    LCMparam = osp_editControlParameters(LCMparam, 'atth2o', '1.0');
                    LCMparam = osp_editControlParameters(LCMparam, 'attmet', '1.0');
                    LCMparam = osp_editControlParameters(LCMparam, 'wconc', '55556');
                    LCMparam = osp_editControlParameters(LCMparam, 'doecc', 'F');
                end
                

                if MRSCont.flags.isMEGA
                    LCMparam = [];
                    LCMparam = osp_editControlParameters(LCMparam, 'srcraw', ['''' MRSCont.files{1} '''']);
                    LCMparam = osp_editControlParameters(LCMparam, 'lprint', '6');
                    LCMparam = osp_editControlParameters(LCMparam, 'lcoord', '9');
                    LCMparam = osp_editControlParameters(LCMparam, 'ltable', '7');
                    LCMparam = osp_editControlParameters(LCMparam, 'lcsv', '11');
                    LCMparam = osp_editControlParameters(LCMparam, 'key', '210387309');
                    LCMparam = osp_editControlParameters(LCMparam, 'owner', '''Osprey processed spectra''');
                    LCMparam = osp_editControlParameters(LCMparam, 'filbas', ['''' basisSetFile{2} '''']);
                    LCMparam = osp_editControlParameters(LCMparam, 'dkntmn', '0.15');
                    LCMparam = osp_editControlParameters(LCMparam, 'neach', '99');
                    LCMparam = osp_editControlParameters(LCMparam, 'sptype', '''mega-press-3''');
                    if ~isinf(MRSCont.opts.fit.bLineKnotSpace)
                        LCMparam = osp_editControlParameters(LCMparam, 'nobase', 'F');
                    else
                        switch MRSCont.opts.editTarget{1}
                            case 'GABA'
                                LCMparam = osp_editControlParameters(LCMparam, 'dkntmn', '0.6');
                        end
                    end
                    switch MRSCont.opts.editTarget{1}
                        case 'GABA'
                            switch MRSCont.opts.fit.coMM3
                                case {'3to2MM'}
                                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '1');
                                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {['''' sprintf('MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3. @ 3.0 FWHM= %4.2f AMP= 2.',MRSCont.opts.fit.FWHMcoMM3/(MRSCont.processed.metab{kk}.txfrq/1000000)) '''']});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''GABA+MM09'''});
                                case {'none','1to1GABA'}
                                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '1');
                                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.'''});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau'''});
                                case {'fixedGauss'}
                                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '2');
                                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.''',...
                                                                                              ['''' sprintf('MM30 @ 3.0  +- .02 FWHM= .085 <  %4.2f +- .35 AMP= 2.',MRSCont.opts.fit.FWHMcoMM3/(MRSCont.processed.metab{kk}.txfrq/1000000)) '''']});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''GABA+MM30'''});
                                case {'1to1GABAsoft'}
                                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '2');
                                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.''',...
                                                                                              ['''' sprintf('MM30 @ 3.0  +- .02 FWHM= .085 <  %4.2f +- .35 AMP= 2.',MRSCont.opts.fit.FWHMcoMM3/(MRSCont.processed.metab{kk}.txfrq/1000000)) '''']});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''GABA+MM30'''});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chrato', {'''GABA/MM30 = 1.0 +- .1'''});
                                case {'3to2MMsoft'}
                                    LCMparam = osp_editControlParameters(LCMparam, 'nsimul', '2');
                                    LCMparam = osp_editControlParameters(LCMparam, 'chsimu', {'''MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.''',...
                                                                                              ['''' sprintf('MM30 @ 3.0 +- .02 FWHM= .085 <  %4.2f +- .35 AMP= 2.',MRSCont.opts.fit.FWHMcoMM3/(MRSCont.processed.metab{kk}.txfrq/1000000)) '''']});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chcomb', {'''PCh+GPC''','''Cr+PCr''','''NAA+NAAG''','''Glu+Gln''','''Glc+Tau''','''GABA+MM30'''});
                                    LCMparam = osp_editControlParameters(LCMparam, 'chrato', {'''MM30/MM09 = 0.66 +- .2'''});
                            end
                            LCMparam = osp_editControlParameters(LCMparam, 'namrel', '''NAA+NAAG''');
                    end
                    
                    LCMparam = osp_editControlParameters(LCMparam, 'chomit', chOmitList{2});                   
                    LCMparam = osp_editControlParameters(LCMparam, 'ppmst',  ['' sprintf('%4.2f', MRSCont.opts.fit.range(2)) '']);
                    LCMparam = osp_editControlParameters(LCMparam, 'ppmend', ['' sprintf('%4.2f', MRSCont.opts.fit.range(1)) '']);
                    if isfield(MRSCont.opts.fit, 'GAP') && isfield(MRSCont.opts.fit.GAP, 'diff1')
                        if ~isempty(MRSCont.opts.fit.GAP.diff1)
                            LCMparam = osp_editControlParameters(LCMparam, 'ppmgap11',  ['' sprintf('%4.2f', MRSCont.opts.fit.GAP.diff1(2)) '']);
                            LCMparam = osp_editControlParameters(LCMparam, 'ppmgap21', ['' sprintf('%4.2f', MRSCont.opts.fit.GAP.diff1(1)) '']);
                        end
                    end
                    % Add water-scaling-related flags only if water reference
                    % data has been provided
                    if MRSCont.flags.hasRef || MRSCont.flags.hasWater
                        LCMparam = osp_editControlParameters(LCMparam, 'dows', 'T');
                        LCMparam = osp_editControlParameters(LCMparam, 'atth2o', '1.0');
                        LCMparam = osp_editControlParameters(LCMparam, 'attmet', '1.0');
                        LCMparam = osp_editControlParameters(LCMparam, 'wconc', '55556');
                        LCMparam = osp_editControlParameters(LCMparam, 'doecc', 'F');
                    end

                end
                
            end

%% Metabolite model

    metFitTime = tic;
    MRSCont.processed.(MetabSpecName){1}.nucleus = {'1H'};
    x_vec=[];
    y_vec=[];
    z_vec=[];

    saveDestination = fullfile(MRSCont.outputFolder, 'LCModelFiles');
    if ~exist(fullfile(saveDestination,'metabs'),'dir')
        mkdir(fullfile(saveDestination,'metabs'));      
    end
    if MRSCont.flags.hasWater && ~exist(fullfile(saveDestination,'w'),'dir')
        mkdir(fullfile(saveDestination,'w'));
    end  
    te                  = MRSCont.processed.(MetabSpecName){1}.te;

    if ~exist(fullfile(MRSCont.outputFolder, 'LCMoutput'), 'dir')
        mkdir(fullfile(MRSCont.outputFolder, 'LCMoutput'));
    end

    % Unpack data into vector for parallel processing
    ind = 1;
    for z = 1 : MRSCont.processed.(MetabSpecName){1}.nZvoxels
        for x = 1 : MRSCont.processed.(MetabSpecName){1}.nXvoxels
            for y = 1 : MRSCont.processed.(MetabSpecName){1}.nYvoxels                              
                mask_vec(ind) = mask(x,y,z);
                ind = ind + 1;
                x_vec=[ x_vec x];
                y_vec=[ y_vec y];
                z_vec=[ z_vec z];
            end
        end
    end    

    
    % Prepare results vectors
    x_vec(mask_vec==0)=[];
    y_vec(mask_vec==0)=[];
    z_vec(mask_vec==0)=[];
    mask_vec(mask_vec==0)=[];
    ind = 1;
    for vx = 1:  length(mask_vec)
        nameData=['MRSI_temp_' num2str(x_vec(vx)) '_' num2str(y_vec(vx)) '_' num2str(z_vec(vx))];
        nameData         = fullfile(saveDestination,'metabs', [nameData '_LCM.RAW']);
        data=op_takeVoxel(MRSCont.processed.(MetabSpecName){1},[x_vec(vx) y_vec(vx) z_vec(vx)]);
        RF              = io_writelcm(data,nameData,te);
        if MRSCont.flags.hasWater
            water = op_takeVoxel(MRSCont.processed.w{1},[x_vec(vx) y_vec(vx) z_vec(vx)]);
            nameWater=['MRSIwater_temp_' num2str(x_vec(vx)) '_' num2str(y_vec(vx)) '_' num2str(z_vec(vx))];
            nameWater         = fullfile(saveDestination,'w', [nameWater '_LCM_REF.RAW']);
            RF              = io_writelcm(water,nameWater,te);
        else
            water = [];
            nameWater=[];
        end        
        [control_name_vec{ind}]=osp_writelcm_control_single(data,nameData,nameWater,LCMparam, MRSCont.outputFolder);
        ind = ind + 1;
    end

    WaitMessage = parfor_wait(length(mask_vec),'Waitbar',true,'ReportInterval',round(length(mask_vec)/20),'CurrentStep','Model Metabolites');
    if parallel_flag % Parallel computing

        parfor vx = 1:  length(mask_vec)
                callLCModel(control_name_vec(vx), pathLCModelBinaryFile);
                WaitMessage.Send;
        end
        WaitMessage.Destroy;
        delete(p);


    else    % Sequential processing
        for vx = 1:  length(mask_vec)
                callLCModel(control_name_vec(vx), pathLCModelBinaryFile);
                WaitMessage.Send;
        end
        WaitMessage.Destroy;
    end

         % Load LCModel results, store as fit object, reorder the results into a matrix
         % Get names first
         MRSCont.fit.metab = cell(MRSCont.processed.(MetabSpecName){1}.nXvoxels,MRSCont.processed.(MetabSpecName){1}.nYvoxels,MRSCont.processed.(MetabSpecName){1}.nZvoxels);   
         MRSCont.fit.water.amplitudes = zeros(MRSCont.processed.(MetabSpecName){1}.nXvoxels,MRSCont.processed.(MetabSpecName){1}.nYvoxels,MRSCont.processed.(MetabSpecName){1}.nZvoxels);
         fitParams = readLCMFitParams_single(control_name_vec{floor(length(mask_vec)/2)},[]);
         names = fitParams.name;
         [combs, ~] = ismember(names, comboNames);
         nonCombs = ~combs;
        for vx = 1:  length(mask_vec)         
            fitParams = readLCMFitParams_single(control_name_vec{vx},[]);
            data.fids = ifft(ifftshift(hilbert(flip(fitParams.data)), 1), [], 1);
            model = FitObject(data, [], []);
            model.Data.ppm = flip(fitParams.ppm)';
            model.Model{1,1}.fit.fit = hilbert(flip(fitParams.completeFit));
            model.Model{1,1}.fit.baseline = hilbert(flip(fitParams.baseline));
            model.Model{1,1}.fit.residual = hilbert(flip(fitParams.residual));
            if ~isnan(fitParams.ampl)
                model.Model{1,1}.fit.metabs = hilbert(flip(fitParams.indivMets(:,nonCombs),1));
            else
                model.Model{1,1}.fit.metabs = hilbert(flip(fitParams.indivMets));
            end
            model.Model{1,1}.parsOut.ph0 = fitParams.ph0;
            model.Model{1,1}.parsOut.ph0 = fitParams.ph1;
            if ~isnan(fitParams.ampl)
                model.Model{1,1}.parsOut.metAmpl = fitParams.ampl(nonCombs)';
                names = fitParams.name;
                model.Model{1,1}.CRLB = array2table(fitParams.CRLB,'VariableNames',names);
            else
                model.Model{1,1}.parsOut.metAmpl = ones(1,length(MRSCont.opts.MRSI.LCM.includeMetabs)) * NaN;
                model.Model{1,1}.CRLB = array2table(ones(1,length(names)) * NaN,'VariableNames',names);
            end

            model.step =1;
            model.Options{1}.optimFreqFitRange = [MRSCont.opts.fit.range(1), MRSCont.opts.fit.range(2)];
            model.Options{1}.gap = [];
            model.BasisSets.names = fitParams.name;
            model.BasisSets.includeInFit = nonCombs;
            MRSCont.fit.metab{x_vec(vx),y_vec(vx),z_vec(vx)} = model;
            MRSCont.fit.water.amplitudes(x_vec(vx),y_vec(vx),z_vec(vx)) = fitParams.h2oarea;
        end

        %% Update flags, duration and save the final MRS container
        MRSCont.flags.didFit = 1;
        time = toc(metFitTime);
        MRSCont.runtime.FitMet = time;
        MRSCont.runtime.Fit = MRSCont.runtime.Fit + MRSCont.runtime.FitMet;
        save(fullfile(outputFolder, outputFile), 'MRSCont','-v7.3');
    
        %% Export the model results
        export_model_to_NII(MRSCont,MRSCont.processed.(MetabSpecName){1},MRSCont.fit.metab ,fullfile(outputFolder,'nii-export',['fit_raw_metab']),1);
end
    