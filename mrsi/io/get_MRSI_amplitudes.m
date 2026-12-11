function MRSI_model = get_MRSI_amplitudes(FitMatrix)
%% MRSI_model = get_MRSI_amplitudes(FitMatrix)
%   Gets amplitude and CRLB results from fit object into a struct of
%   matricies
%
%   USAGE:
%       MRSI_model = get_MRSI_amplitudes(FitMatrix)
%
%   INPUTS:
%       FitMatrix = Matrix of Osprey 3.0 fit objects
%
%   OUTPUTS:
%       out     = MRSI model struct with amplitudes and relative CRLBs
%
%   AUTHOR:
%       Helge Zöllner (Johns Hopkins University, 2025-08-04)
%       hzoelln2@jhmi.edu
%
%   HISTORY:
%       2025-08-04: First version of the code.
%% Export data

    % Get the matrix dimensions
    dims = size(FitMatrix);
    if length(dims) == 2
        dims(end+1) = 1;
    end

    % Get metabolite names from fit object
    non_zero = find(~cellfun('isempty', FitMatrix));
    temp = FitMatrix{non_zero(floor(length(non_zero)/2))};
    metaboliteNames = temp.Model{end}.CRLB.Properties.VariableNames;

    % Initialize empty matrices
    MRSI_model.amplitudes = zeros(size(temp.Model{end}.CRLB,2),size(FitMatrix,1),size(FitMatrix,2),size(FitMatrix,3));
    MRSI_model.relCRLBs = zeros(size(temp.Model{end}.CRLB,2),size(FitMatrix,1),size(FitMatrix,2),size(FitMatrix,3));

    % Typical metabolite names for combination calcualtions
    typicalMetaboliteCombinations = {'NAA','NAAG';'GPC','PCh';'Cr','PCr';'Glu','Gln';'EA','PE';'GABA','MM3co'; 'GABA', 'MM3to2';...
                                     'NAAAce','NAAGAc';'CrCH3','PCrCH3';'CrCH2p','PCrCH2';...
                                     'GPCCH3','PChCH3'; 'Lac', 'MM14'}; 
    MetaboliteCombinationNames = {'tNAA','tCho','tCr','Glx','tEA','GABA+','GABA+','tNAAAce','tCrCH3','tCrCH2','tChoCH3','Lac+'};
    
    requireBothConstituents = false;
    nComb    = numel(MetaboliteCombinationNames);
    sortKey  = inf(1, nComb); 
    
    for ii = 1:nComb
        pair = typicalMetaboliteCombinations(ii, :);
    
   
        loc   = cell(1, 2);
        for jj = 1:2
            pos = find(strcmp(metaboliteNames, pair{jj}), 1);
            if ~isempty(pos)
                loc{jj} = pos;
            end
        end
        found = ~cellfun(@isempty, loc);
    
        if (requireBothConstituents && all(found)) || (~requireBothConstituents && any(found))
            sortKey(ii) = min([loc{found}]);
        end
    end
    
    keep = find(isfinite(sortKey));
    [~, order] = sort(sortKey(keep));
    keep = keep(order);
    
    typicalMetaboliteCombinations = typicalMetaboliteCombinations(keep, :);
    MetaboliteCombinationNames    = MetaboliteCombinationNames(keep);

    % Loop over names to find combined metabolite names
    AddedMetaboliteIndex =[];
    AddedMetaboliteIndices = [];
    AddedMetaboliteCombinations = 0;
    for mm = 1 : length(MetaboliteCombinationNames)
        idx_1 = find(strcmp(metaboliteNames,typicalMetaboliteCombinations{mm,1}));        
        idx_2 = find(strcmp(metaboliteNames,typicalMetaboliteCombinations{mm,2}));
        if  ~isempty(idx_1) && ~isempty(idx_2)                                   
            AddedMetaboliteCombinations = AddedMetaboliteCombinations + 1;
            AddedMetaboliteIndex(end+1) = mm;
            AddedMetaboliteIndices(1,end+1) = idx_1;
            AddedMetaboliteIndices(2,end) = idx_2;
        end
    end

    % Fill matricies with all results
    for z = 1: dims(3)
        for x = 1: dims(1)
            for y = 1: dims(2)
                if ~isempty(FitMatrix{x,y,z})
                    MRSI_model.amplitudes(1:size(temp.Model{end}.fit.metabs,2),x,y,z) = FitMatrix{x,y,z}.Model{end}.parsOut.metAmpl(1,:);   
                    for mm = 1 : AddedMetaboliteCombinations
                        MRSI_model.amplitudes(size(temp.Model{end}.fit.metabs,2)+mm,x,y,z) = FitMatrix{x,y,z}.Model{end}.parsOut.metAmpl(1,AddedMetaboliteIndices(1,mm)) + FitMatrix{x,y,z}.Model{end}.parsOut.metAmpl(1,AddedMetaboliteIndices(2,mm));
                    end                    
                    MRSI_model.relCRLBs(:,x,y,z) = FitMatrix{x,y,z}.Model{end}.CRLB{:,:};
                end
            end
        end
    end

end