classdef MASSRMADE < ALGORITHM
% <2026> <single> <real>
% Multi-agent self-supervised state representation for MADE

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
            %% Initialize the population and three DDQN agents
            N       = Problem.N;
            network = struct('CriticHiddenSizes',[64 64]);
            options = struct('LearningRate',1e-4,'MiniBatchSize',32,'ReplayCapacity',5000);
            Agent   = MULTIAGENT({'DDQN',@(s)s(:,1),3,network;
                                 'DDQN',@(s)s(:,2),4,network;
                                 'DDQN',@(s)s(:,3),4,network},@MASSRMADEReward,options);

            %% Generate random population and collect MASSR observations
            Population = Problem.Initialization();
            warmFE     = ceil(0.2*Problem.maxFE);
            % Each column selects six guidance targets for one agent
            roles      = [1 1 1;2 2 2;3 4 7;7 6 10;8 9 11;9 11 12];
            encoder    = MASSREncoder(Problem.D+Problem.M,roles);
            [X,G]      = MASSRFeatures(Population,Problem,Population,0,0,0);
            encoder.collect(X,G);
            warmup     = cell(0,4);
            stagnation = 0;
            window     = 0.1*Problem.maxFE/N;

            %% Optimization
            while Algorithm.NotTerminated(Population)
                % Train MASSR once and freeze the state representation
                if ~encoder.Ready && Problem.FE >= warmFE
                    encoder.fit();
                    % Encode warm-up transitions with the frozen representation.
                    MASSRReplay(Agent,encoder,warmup);
                    warmup = cell(0,4);
                    state  = Agent.State(encoder.encode(X));
                end

                % Select a configuration from the agent-specific states
                if encoder.Ready
                    action = Agent.Action(state);
                    limit  = Problem.maxFE;
                else
                    action = {randi(3),randi(4),randi(4)};
                    limit  = warmFE;
                end

                % Generate differential offspring and apply greedy replacement
                previous = Population;
                count    = min(N,ceil(limit-Problem.FE));
                [Population,replacement] = MASSRMADEGeneration(Problem,Population,action,count);
                reward   = Agent.Reward(previous,Population,replacement);

                % Update the agents or collect representation-learning targets
                if encoder.Ready
                    X         = MASSRFeatures(Population,Problem);
                    nextState = Agent.State(encoder.encode(X));
                    Agent.StoreExperience(state,action,reward,nextState);
                    Agent.Train();
                    state = nextState;
                else
                    before      = min(previous.objs);
                    improvement = (before-min(Population.objs))/max(abs(before),1e-12);
                    stagnation  = (stagnation+1)*(improvement<=1e-6);
                    oldX        = X;
                    [X,G]       = MASSRFeatures(Population,Problem,previous,improvement,stagnation/window,replacement);
                    encoder.collect(X,G);
                    warmup(end+1,:) = {oldX,action,reward,X};
                end
            end
        end
    end
end