function reward = MASSRCMODRLReward(previous,current,survival)
% CMODRL's shared archive reward over one configuration interval

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    reward = 0;
    if nargin > 0
        old         = previous.objs;
        now         = current.objs;
        convergence = mean(sum(old,2))-mean(sum(now,2));
        diversity   = sum(max(now,[],1)-min(now,[],1))-sum(max(old,[],1)-min(old,[],1));
        feasibility = mean(sum(max(0,previous.cons),2))-mean(sum(max(0,current.cons),2));
        reward      = 1000*(convergence+diversity+feasibility+survival);
    end
end