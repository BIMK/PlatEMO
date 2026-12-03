classdef MASSRMARLACSparse < ALGORITHM
% <2026> <multi> <real/integer/binary> <large/none> <constrained/none> <sparse>
% Multi-agent self-supervised state representation for multi-agent reinforcement learning assisted algorithm configuration for sparse multi-objective optimization

%------------------------------- Reference --------------------------------
% X. Liu, Y. Tian, S. Yang, Z. Sheng, and X. Zhang. A multi-agent
% self-supervised state representation framework for automated algorithm
% configuration. IEEE Transactions on Evolutionary Computation, 2026.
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
            %% Initialize the four configuration agents
            % Variable fitness, population ratio, variation operator, and GA parameters
            Agent = MULTIAGENT({'PPO',  @(s)s(:,1),3,       [];
                                'DDPG', @(s)s(:,2),[0.5 1], [];
                                'PPO',  @(s)s(:,3),3,       [];
                                'DDPG', @(s)s(:,4),[0 1],   []},@MASSRSparseReward);
            [Population,run] = MASSRSparseInitialization(Problem);

            %% Collect early observations for MASSR
            % Guidance columns follow the four agents listed above
            roles      = [1 1 1 1;2 3 2 2;3 7 7 7;7 8 8 10;8 9 9 11;10 10 11 12];
            encoder    = MASSREncoder(Problem.D+Problem.M,roles);
            warmFE     = ceil(0.2*Problem.maxFE);
            window     = 0.1*Problem.maxFE/Problem.N;
            stagnation = 0;
            [X,G]      = MASSRFeatures(Population,Problem,Population,0,0,0);
            encoder.collect(X,G);

            %% Optimization
            while Algorithm.NotTerminated(Population)
                % Train MASSR once and freeze the state representation
                if ~encoder.Ready && Problem.FE >= warmFE
                    encoder.fit();
                    state = Agent.State(encoder.encode(X));
                end

                % Select a configuration from the learned states or sample it randomly
                if encoder.Ready
                    action = Agent.Action(state);
                    limit  = Problem.maxFE;
                else
                    action = {randi(3),0.5+0.5*rand,randi(3),rand};
                    limit  = warmFE;
                end

                % Execute one generation using the MARL-AC-Sparse search rules
                previous = Population;
                count    = min(Problem.N,ceil(limit-Problem.FE));
                [Population,run,Offspring] = MASSRSparseGeneration(Problem,Population,run,action,count);
                reward   = Agent.Reward(previous,Population);

                % Update the agents or collect representation-learning targets
                if encoder.Ready
                    X         = MASSRFeatures(Population,Problem);
                    nextState = Agent.State(encoder.encode(X));
                    % PPO uses only transitions sampled by the original agent policies.
                    Agent.StoreExperience(state,action,reward,nextState);
                    Agent.Train();
                    state = nextState;
                else
                    stagnation  = (stagnation+1)*(reward<=1e-6);
                    replacement = mean(arrayfun(@(p)any(p==Offspring),Population));
                    [X,G]       = MASSRFeatures(Population,Problem,previous,reward,stagnation/window,replacement);
                    encoder.collect(X,G);
                end
            end
        end
    end
end