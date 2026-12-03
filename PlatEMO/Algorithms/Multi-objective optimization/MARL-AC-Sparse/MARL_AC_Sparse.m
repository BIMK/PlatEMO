classdef MARL_AC_Sparse < ALGORITHM
% <2026> <multi> <real/integer/binary> <large/none> <constrained/none> <sparse>
% Multi-agent reinforcement learning assisted algorithm configuration for sparse multi-objective optimization

%------------------------------- Reference --------------------------------
% X. Liu, Y. Tian, S. Yang, Y. Jin, and X. Zhang. An automated evolutionary
% algorithm configuration framework based on multi-agent reinforcement
% learning. IEEE Transactions on Evolutionary Computation, 2026.
%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    methods
        function main(Algorithm,Problem)
            %% Initialization
            Agent = MULTIAGENT({'PPO',  @(s)s{1}, 3,         [];
                                'DDPG', @(s)s{2}, [0.5 1],   [];
                                'PPO',  @(s)s{3}, 3,         [];
                                'DDPG', @(s)s{4}, [0 1],     []},@SparseHVReward);
            [Population,run] = InitializeSparse(Problem);
            state = Agent.State(SparseState(Problem,Population,run.Mask));

            %% Optimization
            while Algorithm.NotTerminated(Population)
                action           = Agent.Action(state);
                previous         = Population;
                [Population,run] = SparseGeneration(Problem,Population,run,action);
                nextState        = Agent.State(SparseState(Problem,Population,run.Mask));
                reward           = Agent.Reward(previous,Population);
                Agent.StoreExperience(state,action,reward,nextState);
                Agent.Train();
                state = nextState;
            end
        end
    end
end