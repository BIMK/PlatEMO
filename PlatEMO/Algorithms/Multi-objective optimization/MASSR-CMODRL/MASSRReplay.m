function MASSRReplay(Agent,encoder,experience)
% Encode early transitions with the frozen MASSR representation

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    for i = 1 : size(experience,1)
        state     = Agent.State(encoder.encode(experience{i,1}));
        nextState = Agent.State(encoder.encode(experience{i,4}));
        Agent.StoreExperience(state,experience{i,2},experience{i,3},nextState);
    end
end