classdef MASSRCMODRL < ALGORITHM
% <2026> <multi> <real> <constrained>
% Multi-agent self-supervised state representation for CMODRL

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
            %% Parameter setting
            reward_step = Algorithm.ParameterSet(5);

            %% Initialize the agents and populations
            network = struct('ActorHiddenSizes',[30 30],'CriticHiddenSizes',[30 30]);
            options = struct('DiscountFactor',0.95,'MiniBatchSize',32,'ReplayCapacity',200);
            % MASSR uses a normalized action to configure the current CV scale.
            Agent = MULTIAGENT({'DDPG',@(s)s(:,1),[0 1],network;
                                'DDQN',@(s)s(:,2),2,network},@MASSRCMODRLReward,options);
            N  = Problem.N;
            N2 = ceil(N/2);
            run.Population1 = Problem.Initialization(N);
            run.Population2 = Problem.Initialization(N2);
            Archive         = EnvironmentalSelection([run.Population1,run.Population2],N,true);
            run.Fitness1    = CalFitness(run.Population1.objs,run.Population1.cons);
            run.Fitness2    = CalFitness(run.Population2.objs);
            initialCV       = mean(sum(max(0,run.Population1.cons),2));
            action          = {rand/5,2};
            epsilon         = double(action{1})*initialCV;

            %% Collect early observations for MASSR
            warmFE     = ceil(0.2*Problem.maxFE);
            roles      = [1 1;2 2;3 7;4 8;5 9;10 11];
            encoder    = MASSREncoder(Problem.D+Problem.M,roles);
            [X,G]      = MASSRFeatures(run.Population1,Problem,run.Population1,0,0,0);
            encoder.collect(X,G);
            experience = cell(0,4);
            generation = 0;
            step       = 0;
            stagnation = 0;
            window     = 0.1*Problem.maxFE/(N+N2);

            %% Three-stage search: initial GA, random configuration, and learned configuration
            while Algorithm.NotTerminated(Archive)
                generation = generation+1;
                % Train once at a decision boundary and encode the collected transitions.
                if ~encoder.Ready && Problem.FE >= warmFE && step == 0
                    encoder.fit();
                    state = Agent.State(encoder.encode(X));
                    Agent.Action(state);  % Initialize the original agent networks before replay training
                    MASSRReplay(Agent,encoder,experience);
                    experience = cell(0,4);
                    Agent.Train();
                end

                % Keep the initial GA configuration for the first 100 generations.
                if generation > 100 && step == 0
                    startX       = X;
                    startArchive = Archive;
                    survival     = 0;
                    if encoder.Ready
                        state = Agent.State(encoder.encode(X));
                    end
                    averageCV = mean(sum(max(0,run.Population1.cons),2));
                    if averageCV == 0
                        % Reinitialize the tolerance scale as in CMODRL (Equation 17).
                        averageCV = initialCV;
                    end
                    if generation <= 600 || ~encoder.Ready || rand < 0.05
                        action = {rand/5,randi(2)};
                    else
                        action = Agent.Action(state);
                    end
                    epsilon = double(action{1})*averageCV;
                end

                % Hold the selected tolerance and operator for reward_step generations.
                LastPopulation = run.Population1;
                LastArchive    = Archive;
                [run,Archive,offspringSurvival,children] = MASSRCMODRLGeneration(Problem,run,Archive,action{2},epsilon);

                % Observe each generation during representation learning.
                if ~encoder.Ready
                    before      = mean(sum(LastArchive.objs,2));
                    improvement = (before-mean(sum(Archive.objs,2)))/max(abs(before),1e-12);
                    stagnation  = (stagnation+1)*(improvement<=1e-6);
                    replacement = mean(arrayfun(@(p)any(p==children),run.Population1));
                    [X,G]       = MASSRFeatures(run.Population1,Problem,LastPopulation,improvement,stagnation/window,replacement);
                    encoder.collect(X,G);
                else
                    X = MASSRFeatures(run.Population1,Problem);
                end

                % Reward the whole decision interval, including offspring survival in the archive.
                if generation > 100
                    survival = survival+offspringSurvival;
                    step = step+1;
                    if step == reward_step || Problem.FE >= Problem.maxFE
                        reward = Agent.Reward(startArchive,Archive,survival/step);
                        if encoder.Ready
                            nextState = Agent.State(encoder.encode(X));
                            Agent.StoreExperience(state,action,reward,nextState);
                            Agent.Train();
                        else
                            experience(end+1,:) = {startX,action,reward,X};
                        end
                        step = 0;
                    end
                end
            end
        end
    end
end