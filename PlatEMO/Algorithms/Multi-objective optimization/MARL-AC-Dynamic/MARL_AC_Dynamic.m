classdef MARL_AC_Dynamic < ALGORITHM
% <2026> <multi> <real> <dynamic>
% Multi-agent reinforcement learning assisted algorithm configuration for dynamic multi-objective optimization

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
            Agent = MULTIAGENT({'PPO', @(s)s{1}, 4, [];
                                'PPO', @(s)s{2}, 4, [];
                                'PPO', @(s)s{3}, 4, []},@HVReward, ...
                                struct('DiscountFactor',0.95));
            [Population,run] = InitializeDynamic(Problem);
            state = Agent.State(DynamicState(Problem,Population,Population,run));

            %% Optimization
            while Algorithm.NotTerminated(Population)
                % Detect changes, apply the response, and search for one generation
                [Population,run,state,action,baseline] = DynamicStep(Problem,Population,run,Agent,state);
                % Learn from the executed actions and shared HV gain
                nextState = Agent.State(DynamicState(Problem,baseline,Population,run));
                reward    = Agent.Reward(baseline,Population);
                Agent.StoreExperience(state,action,reward,nextState);
                Agent.Train();
                state = nextState;

                % Return populations from all detected environments in time order
                if Problem.FE >= Problem.maxFE
                    Population = [run.archive,Population];
                    [~,order]  = sort(Population.adds(zeros(numel(Population),1)));
                    Population = Population(order);
                end
            end
        end
    end
end