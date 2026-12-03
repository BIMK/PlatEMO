function reward = MASSRMADEReward(previous,current,replacement)
% Reward improvement in the best and mean objectives and replacement ratio

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    % MULTIAGENT initializes the reward callback with no inputs.
    reward = 0;
    if nargin > 0
        old    = previous.objs;
        now    = current.objs;
        reward = min(old)-min(now)+mean(old)-mean(now)+replacement;
    end
end