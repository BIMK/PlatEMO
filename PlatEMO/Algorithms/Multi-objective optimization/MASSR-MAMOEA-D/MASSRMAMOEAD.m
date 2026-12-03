classdef MASSRMAMOEAD < ALGORITHM
% <2026> <multi> <real>
% Multi-agent self-supervised state representation for MAMOEA/D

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
            %% Initialize decomposition and four DDQN configuration agents
            [W,Problem.N] = UniformPoint(Problem.N,Problem.M);
            N             = Problem.N;
            network       = struct('CriticHiddenSizes',[64 64]);
            options       = struct('LearningRate',1e-4,'MiniBatchSize',32,'ReplayCapacity',5000);
            Agent         = MULTIAGENT({'DDQN',@(s)s(:,1),2,network;
                                       'DDQN',@(s)s(:,2),4,network;
                                       'DDQN',@(s)s(:,3),4,network;
                                       'DDQN',@(s)s(:,4),4,network},@MASSRMAMOEADReward,options);

            %% Generate random population and decomposition neighborhoods
            Population    = Problem.Initialization();
            Archive       = Population;
            Z             = min(Population.objs,[],1);
            [~,neighbors] = sort(pdist2(W,W),2);
            interval      = floor(0.05*Problem.maxFE/N);
            cooling       = interval;
            score         = IGD(Population,Problem.optimum);
            Agent.Reward(score);
            stagnation    = 0;
            window        = 0.1*Problem.maxFE/N;

            %% Collect early observations for MASSR
            warmFE  = ceil(0.2*Problem.maxFE);
            % Each column selects six guidance targets for one agent
            roles   = [1 1 1 1;2 4 2 2;3 5 7 7;4 7 8 10;5 8 9 11;6 9 11 12];
            encoder = MASSREncoder(Problem.D+Problem.M,roles);
            [X,G]   = MASSRFeatures(Population,Problem,Population,0,0,0);
            encoder.collect(X,G);
            warmup  = cell(0,4);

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
                available = cooling==0 && Problem.FE<0.9*Problem.maxFE;

                % Select a configuration from the agent-specific states
                if encoder.Ready
                    action = Agent.Action(state);
                    % Apply the cooldown before storing the executed configuration.
                    if ~available
                        action{1} = 1;
                    end
                    limit = Problem.maxFE;
                else
                    action = {randi(1+available),randi(4),randi(4),randi(4)};
                    limit  = warmFE;
                end

                % Adjust weights when the cooldown permits adaptation
                previous = Population;
                if action{1} == 2
                    [Population,W] = MASSRMAMOEADWeights(Population,W,Z,Archive);
                    [~,neighbors]  = sort(pdist2(W,W),2);
                    cooling        = interval;
                end

                % Generate offspring and replace neighboring subproblems
                count = min(N,ceil(limit-Problem.FE));
                [Population,Z,children,replacements] = MASSRMAMOEADGeneration(Problem,Population,W,Z,neighbors,action,count);

                % Maintain the archive and calculate the shared IGD reward
                Archive       = MASSRMAMOEADArchive(Archive,children,floor(1.5*N));
                cooling       = max(cooling-1,0);
                previousScore = score;
                score         = IGD(Population,Problem.optimum);
                reward        = Agent.Reward(score);

                % Update the agents or collect representation-learning targets
                if encoder.Ready
                    X         = MASSRFeatures(Population,Problem);
                    nextState = Agent.State(encoder.encode(X));
                    Agent.StoreExperience(state,action,reward,nextState);
                    Agent.Train();
                    state = nextState;
                else
                    improvement = (previousScore-score)/max(abs(previousScore),1e-12);
                    stagnation  = (stagnation+1)*(improvement<=1e-6);
                    oldX        = X;
                    [X,G]       = MASSRFeatures(Population,Problem,previous,improvement,stagnation/window,min(replacements/N,1));
                    encoder.collect(X,G);
                    warmup(end+1,:) = {oldX,action,reward,X};
                end
            end
        end
    end
end