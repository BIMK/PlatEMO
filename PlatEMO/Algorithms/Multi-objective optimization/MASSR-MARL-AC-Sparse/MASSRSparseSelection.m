function [Population,Dec,Mask,Fitness] = MASSRSparseSelection(Population,Dec,Mask,N)
% Apply SPEA2 selection and retain the corresponding latent decisions and masks

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    [~,uniqueRows]       = unique(Population.objs,'rows');
    candidates           = Population(uniqueRows);
    [Population,Fitness] = EnvironmentalSelection(candidates,min(N,numel(candidates)));
    selected = arrayfun(@(p)find(p==candidates,1),Population);
    rows     = uniqueRows(selected);
    Dec      = Dec(rows,:);
    Mask     = Mask(rows,:);
end