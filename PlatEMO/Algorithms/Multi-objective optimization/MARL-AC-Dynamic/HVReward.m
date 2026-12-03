function reward = HVReward(previous,current)
% Shared relative HV change, using the original pairwise reference point

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    if nargin == 0
        reward = 0;
        return;
    end
    F         = [previous.objs;current.objs];
    upper     = max(F,[],1);
    span      = upper-min(F,[],1);
    span(span<1e-12) = 1;
    reference = upper+0.1*span;
    before    = HV(previous,reference);
    after     = HV(current,reference);
    reward    = min(1,max(-1,(after-before)/(abs(before)+1e-12)));
end