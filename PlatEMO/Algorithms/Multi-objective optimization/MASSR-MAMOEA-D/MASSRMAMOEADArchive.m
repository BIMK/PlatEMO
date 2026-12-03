function Archive = MASSRMAMOEADArchive(Archive,Offspring,capacity)
% Maintain unique nondominated solutions and truncate by local sparsity

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    Archive        = [Archive,Offspring];
    rank           = NDSort(Archive.objs,1);
    Archive        = Archive(rank==1);
    [~,uniqueRows] = unique(Archive.objs,'rows','stable');
    Archive        = Archive(uniqueRows);
    if numel(Archive) <= capacity
        return;
    end
    D                    = pdist2(Archive.objs,Archive.objs);
    D(1:size(D,1)+1:end) = inf;
    while numel(Archive) > capacity
        ordered         = sort(D,2);
        sparsity        = prod(ordered(:,1:min(size(D,1)-1,size(Archive.objs,2))),2);
        [~,remove]      = min(sparsity);
        Archive(remove) = [];
        D(remove,:)     = [];
        D(:,remove)     = [];
    end
end