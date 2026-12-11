function fitParams = readLCMFitParams_single(ControlFileName,GAP)

name = strrep(ControlFileName,'.control','.table');
name = strrep(name,'LCModelControlFiles','LCMOutput');

% Read the fit results from the .table files
if isfile(name)
    tab                 = mrs_readLcmodelTABLE(name);
else
    error('ERROR! Cannot find LCModel output table file %s. \nVery likely, LCModel has not been executed correctly.\n', name)
end

fitParams.name      = tab.name;
fitParams.CRLB      = tab.SDpct;
fitParams.relConc   = tab.relative_conc;
fitParams.ph0       = tab.ph0;
fitParams.ph1       = tab.ph1;
fitParams.refShift  = tab.refShift;
fitParams.refFWHM   = tab.fwhm;
fitParams.SNR       = tab.snr;

%Remove the - in -CrCH2 because it interferes with the downstream functions
idx = find(strcmp(fitParams.name,'-CrCH2'));
if ~isempty(idx)
    fitParams.name{idx} = 'CrCH2';
end

MetaboliteCombinationNamesOsprey = {'tNAA','tCho','tCr','Glx','tEA','GABA+','GABA+','tNAAAce','tCrCH3','tCrCH2','tChoCH3','Lac+'};
MetaboliteCombinationNamesLCModel = {'NAA+NAAG','PCh+GPC','Cr+PCr','Glu+Gln','EA+PE','GABA+MM3co','GABA+MM09','NAAAce+NAAGAc','CrCH3+PCrCH3','CrCH2p+PCrCH2','GPCCH3+PChCH3','Lac+MM14'};

for kk = 1 : length(MetaboliteCombinationNamesOsprey)
    idx = find(strcmp(fitParams.name,MetaboliteCombinationNamesLCModel{kk}));
    if ~isempty(idx)
        fitParams.name{idx} = MetaboliteCombinationNamesOsprey{kk};
    end
end


% Read the spectrum, fit, and baseline from the .coord files
[ spectra, spectra_metabolites, x_ppm, info ] = mrs_readLcmodelCOORD(strrep(name,'.table','.coord'));
fitParams.ppm           = x_ppm;
if ~isempty(spectra)
    fitParams.data          = spectra(:,1);
    fitParams.completeFit   = spectra(:,2);
    if size(spectra,2) == 3
        fitParams.baseline      = spectra(:,3);
    else
        fitParams.baseline      =zeros(size(spectra,1),1);
    end
    fitParams.residual      = fitParams.data - fitParams.completeFit;


    % Add Nan values for nicer plots
    if ~isempty(GAP)
        idx = find(x_ppm < GAP);
        idx_1 = idx(1);
        idx_2 = idx_1-1;
        fitParams.data(idx_1) = NaN;
        fitParams.data(idx_2) = NaN;
        fitParams.completeFit(idx_1) = NaN;
        fitParams.completeFit(idx_2) = NaN;
        fitParams.baseline(idx_1) = NaN;
        fitParams.baseline(idx_2) = NaN;
        fitParams.residual(idx_1) = NaN;
        fitParams.residual(idx_2) = NaN;
        spectra_metabolites(idx_1,:) = NaN;
        spectra_metabolites(idx_2,:) = NaN;
    end
    
    % The .coord files also contain the individual metabolite fits, BUT only if
    % the estimate is not zero, and the individual metabolite fits include the
    % baseline.
    fitParams.indivMets     = zeros(info.n, length(fitParams.name));
    for rr = 1:length(fitParams.name)
        % Check whether a particular metabolite has been fit
        idxMatch = find(strcmp(info.metabolites, fitParams.name{rr}));
        % If it has been fit, save the fit with the correct index after
        % subtracting the baseline
        if idxMatch
            fitParams.indivMets(:,rr) = spectra_metabolites(:,idxMatch) - fitParams.baseline;
        else
            if ~isempty(GAP)
                fitParams.indivMets(idx_1,rr) = NaN;
                fitParams.indivMets(idx_2,rr) = NaN;
            end
        end
    end
else
    fitParams.data          = zeros(1,1);
    fitParams.completeFit   = zeros(1,1);
    fitParams.baseline      = zeros(1,1);
    fitParams.residual      = zeros(1,1);
    fitParams.indivMets     = zeros(1, length(fitParams.name));
end
% Store amplitudes regardless whether the are fit or not
fitParams.ampl        = tab.concentration';

% Read the raw area of the unsuppressed water peak from the .print file
infoPrint = mrs_readLcmodelPRINT( strrep(name,'.table','.print'));
if isfield(infoPrint,'h2oarea')
    fitParams.h2oarea = infoPrint.h2oarea;
else
    fitParams.h2oarea = NaN;
end



end