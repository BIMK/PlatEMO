function reward = MASSRMAMOEADReward(value)
% Best-so-far IGD triangle reward, reset by the MULTIAGENT constructor.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    persistent initial best progress
    reward = 0;
    if nargin == 0
        initial  = [];
        best     = [];
        progress = 0;
    elseif isempty(initial)
        initial = max(value,1e-12);
        best    = value;
    elseif value < best
        next     = (initial-value)/initial;
        reward   = 0.5*(next^2-progress^2);
        best     = value;
        progress = next;
    end
end