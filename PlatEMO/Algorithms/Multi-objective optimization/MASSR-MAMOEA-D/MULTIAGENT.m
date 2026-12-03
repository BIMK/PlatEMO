classdef MULTIAGENT < handle
%MULTIAGENT - Train agents to configure an evolutionary algorithm online.
%
%   Each agent has its own state and action space. All agents receive the
%   same reward after the algorithm applies their actions.
%
% MULTIAGENT methods:
%   MULTIAGENT      <public>    configure the agents and shared reward
%   State           <public>    calculate the state of each agent
%   Action          <public>    select an action for each agent
%   Reward          <public>    calculate the shared reward
%   StoreExperience <public>    store the transition for training
%   Train           <public>    update the agent networks

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    properties(Access = private)
        config                      % {agent settings, shared reward function}
        options                     % Training hyperparameters
        models = struct([])         % Networks and optimizer states
        replay                      % {transitions, shared rewards, last trained indices}
    end

    methods(Sealed = true)
        function obj = MULTIAGENT(agents,rewardFcn,options)
        %MULTIAGENT - Configure the agents and their shared reward.
        %
        %   Agent = MULTIAGENT(agents,rewardFcn) configures the agents and
        %   their shared reward. The agents cell array has one row per
        %   agent: type, state function, action space, and network definition.
        %
        %   An action count K gives discrete actions 1 to K. A d-by-2
        %   [lower,upper] matrix gives bounds for d continuous variables.
        %   DQN/DDQN use counts, DDPG/TD3/SAC use bounds, and PPO/TRPO
        %   support both. Actions are returned in the same order as the rows.
        %
        %   Use [] in column four for default MLPs. To set hidden sizes, use
        %   a struct with ActorHiddenSizes and CriticHiddenSizes. To supply
        %   custom dlnetwork objects, pass {qNet} for DQN/DDQN,
        %   {actor,critic} for PPO/TRPO/DDPG, or {actor,critic1,critic2} for
        %   TD3/SAC. Networks take one sample per column in a CB dlarray.
        %
        %   State and reward functions accept built-in names or function
        %   handles. Pass [] for agents or rewardFcn to use its default.
        %   The default agents are DDQN and PPO, both using StateProgress.
        %   The default reward function is RewardMeanGain. Built-in rewards
        %   initialize previous quality to zero for each new controller.
        %   Reward callbacks return one scalar and accept the inputs passed
        %   to Reward. A zero-input call resets their persistent history.
        %   The constructor makes this call at the start of each run.
        %   Controllers using the same reward function share its history
        %   within a MATLAB process.
        %
        %   Agent = MULTIAGENT(agents,rewardFcn,options) overrides training
        %   defaults using a scalar struct with fields such as MiniBatchSize.
        %
        %   Example:
        %       Agent = MULTIAGENT({'DQN',  'StateProgress',     2,         [];
        %                           'PPO',  'StateObjStd',       [0.1 0.9], [];
        %                           'DDPG', 'StateDecDiversity', [0.1 1.0], []},'RewardMeanGain');
            if isempty(agents)
                agents = {'DDQN', @StateProgress, 2,         [];
                          'PPO',  @StateProgress, [0.1 0.9], []};
            end
            if isempty(rewardFcn)
                rewardFcn = @RewardMeanGain;
            end

            % Look up local callbacks by name.
            callbacks = localfunctions();
            names     = cellfun(@func2str,callbacks,'UniformOutput',false);
            nAgents   = size(agents,1);
            for k = 1:nAgents
                if ~isa(agents{k,2},'function_handle')
                    agents{k,2} = callbacks{strcmp(names,agents{k,2})};
                end
            end
            if ~isa(rewardFcn,'function_handle')
                rewardFcn = callbacks{strcmp(names,rewardFcn)};
            end
            obj.config = {agents,rewardFcn};

            obj.options = struct( ...
                'LearningRate',1e-3, 'DiscountFactor',0.99, 'TargetRate',0.01, ...
                'MiniBatchSize',64, 'ReplayCapacity',1000, ...
                'GAELambda',0.95, 'Epochs',10, 'ClipRatio',0.2, ...
                'MaxKL',0.01, 'TRPODamping',0.1, 'CGIterations',10, 'BacktrackSteps',10, ...
                'PolicyDelay',2, 'TargetNoise',0.2, 'NoiseClip',0.5, ...
                'EntropyWeight',0.2);
            if nargin > 2
                for field = fieldnames(options).'
                    obj.options.(field{1}) = options.(field{1});
                end
            end
            obj.replay = {cell(nAgents,3),[],zeros(1,nAgents)};
            rewardFcn();
        end

        function state = State(obj,varargin)
        %State - Evaluate each state function and return a cell of columns.
        %
        %   state = Agent.State(Problem,Population) uses the current problem
        %   and population. Custom state functions receive the same inputs
        %   supplied to State and return one numeric vector per agent.
        %
        %   Example:
        %       state = Agent.State(Problem,Population);
            agents = obj.config{1};
            state  = cell(1,size(agents,1));
            for k = 1:numel(state)
                state{k} = reshape(feval(agents{k,2},varargin{:}),[],1);
            end
        end

        function action = Action(obj,state)
        %Action - Return a discrete index or a bounded vector per agent.
        %
        %   action = Agent.Action(state) selects one action per configured
        %   row. The first call uses state to initialize the networks.
        %
        %   Example:
        %       action = Agent.Action(state);
            agents = obj.config{1};
            if isempty(obj.models)
                obj.models = CreateNetworks(state,agents);
            end

            action = cell(size(state));
            for k = 1:numel(state)
                y     = extractdata(predict(obj.models(k).online{1}, ...
                    dlarray(single(state{k}),'CB')));
                space = agents{k,3};
                switch agents{k,1}
                    case {'DQN','DDQN'}
                        if rand < 0.1
                            action{k} = randi(numel(y));
                        else
                            [~,action{k}] = max(y);
                        end

                    case {'DDPG','TD3'}
                        % Map the raw output to the configured action range.
                        bounds    = single(space);
                        action{k} = bounds(:,1)+(tanh(y)+1).*(bounds(:,2)-bounds(:,1))/2;

                    case {'PPO','TRPO','SAC'}
                        if isscalar(space)
                            logits     = double(y);
                            cumulative = cumsum(exp(logits-max(logits)));
                            action{k}  = find(cumulative >= rand*cumulative(end),1);
                        else
                            d         = size(space,1);
                            mu        = y(1:d);
                            sigma     = exp(min(max(y(d+1:2*d),-20),2));
                            z         = mu+sigma.*randn(size(mu));
                            bounds    = single(space);
                            action{k} = bounds(:,1)+(tanh(z)+1).*(bounds(:,2)-bounds(:,1))/2;
                        end
                end
            end
        end

        function reward = Reward(obj,varargin)
        %Reward - Calculate the shared scalar reward.
        %
        %   reward = Agent.Reward(...) forwards its inputs to the reward
        %   function. Built-in rewards use the final input as the population
        %   and retain their history internally. Each run starts with zero
        %   previous quality, and every evaluation computes a quality gain.
        %   Custom rewards define their own inputs and reset on zero inputs.
        %
        %   Example:
        %       reward = Agent.Reward(Population);
            reward = feval(obj.config{2},varargin{:});
        end

        function StoreExperience(obj,state,action,reward,nextState)
        %StoreExperience - Record the states, actions, and reward of one step.
        %
        %   Agent.StoreExperience(state,action,reward,nextState) is called
        %   after calculating the reward and state of the updated population.
        %
        %   Example:
        %       Agent.StoreExperience(state,action,reward,nextState);
            [buffer,rewards,lastTrained] = deal(obj.replay{:});
            transition                   = [state(:),action(:),nextState(:)];
            rewards(end+1)               = reward;
            overflow                     = max(numel(rewards)-obj.options.ReplayCapacity,0);
            for k = 1:numel(buffer)
                buffer{k} = [buffer{k},transition{k}(:)];
                buffer{k} = buffer{k}(:,overflow+1:end);
            end

            obj.replay = {buffer,rewards(overflow+1:end),max(lastTrained-overflow,0)};
        end

        function Train(obj)
        %Train - Update the agent networks from stored transitions.
        %
        %   Agent.Train() is called after StoreExperience. PPO and TRPO
        %   train on new transitions in order. Other agents draw random
        %   minibatches. Training starts when a full minibatch is available.
        %
        %   Example:
        %       Agent.Train();
            [buffer,rewards,lastTrained] = deal(obj.replay{:});
            n                            = numel(rewards);
            if n < obj.options.MiniBatchSize
                return;
            end
            learningRate  = obj.options.LearningRate;
            lossFunctions = {@LossDDPG,@LossTD3,@LossSAC};
            agents        = obj.config{1};

            for k = 1:size(agents,1)
                method = agents{k,1};
                if any(strcmp(method,{'PPO','TRPO'}))
                    index = lastTrained(k)+1:n;
                    if numel(index) < obj.options.MiniBatchSize
                        continue;
                    end
                else
                    index = randperm(n,obj.options.MiniBatchSize);
                end

                batch.x       = dlarray(single(buffer{k,1}(:,index)),'CB');
                batch.u       = single(buffer{k,2}(:,index));
                batch.x2      = dlarray(single(buffer{k,3}(:,index)),'CB');
                batch.r       = single(rewards(index));
                space         = agents{k,3};
                updateTargets = false;
                switch method
                    case {'DQN','DDQN'}
                        g             = dlfeval(@LossDQN,obj.models(k),batch, ...
                            obj.options.DiscountFactor,strcmp(method,'DDQN'));
                        obj.models(k) = UpdateNetworks(obj.models(k),1,g,learningRate);
                        updateTargets = true;

                    case {'DDPG','TD3','SAC'}
                        lossFcn = lossFunctions{strcmp(method,{'DDPG','TD3','SAC'})};
                        % Update the critics first and share their target when using two.
                        [g,target]    = dlfeval(lossFcn,obj.models(k),batch,space,obj.options,2,[]);
                        obj.models(k) = UpdateNetworks(obj.models(k),2,g,learningRate);
                        if ~strcmp(method,'DDPG')
                            g             = dlfeval(lossFcn,obj.models(k),batch, ...
                                space,obj.options,3,target);
                            obj.models(k) = UpdateNetworks(obj.models(k),3,g,learningRate);
                        end
                        updateTargets = ~strcmp(method,'TD3') || ...
                            mod(obj.models(k).adam{2}{3},obj.options.PolicyDelay) == 0;
                        if updateTargets
                            g             = dlfeval(lossFcn,obj.models(k),batch, ...
                                space,obj.options,1,[]);
                            obj.models(k) = UpdateNetworks(obj.models(k),1,g,learningRate);
                        end

                    case {'PPO','TRPO'}
                        % Estimate the values before updating the networks.
                        value     = extractdata(predict(obj.models(k).online{2},batch.x));
                        nextValue = extractdata(predict(obj.models(k).online{2},batch.x2));
                        delta     = batch.r+obj.options.DiscountFactor*nextValue-value;
                        % Accumulate generalized advantages backward through the batch.
                        advantage = zeros(size(delta),'single');
                        carry     = 0;
                        for t = numel(delta):-1:1
                            carry        = delta(t)+obj.options.DiscountFactor* ...
                                obj.options.GAELambda*carry;
                            advantage(t) = carry;
                        end
                        returns   = advantage+value;
                        advantage = (advantage-mean(advantage))/ ...
                            (std(advantage,1)+1e-8);
                        if strcmp(method,'TRPO')
                            obj.models(k).online{1} = UpdateTRPO(obj.models(k).online{1}, ...
                                space,batch.x,batch.u,advantage,obj.options);
                        else
                            % Freeze the old log probabilities across PPO epochs.
                            oldLog = Policy(space, ...
                                extractdata(predict(obj.models(k).online{1},batch.x)),batch.u,[]);
                        end
                        for epoch = 1:obj.options.Epochs
                            order = randperm(numel(index));
                            for first = 1:obj.options.MiniBatchSize:numel(order)
                                j = order(first:min( ...
                                    first+obj.options.MiniBatchSize-1,numel(order)));
                                if strcmp(method,'PPO')
                                    g             = dlfeval(@LossPPO,obj.models(k).online{1}, ...
                                        space,batch.x(:,j),batch.u(:,j),oldLog(j), ...
                                        advantage(j),obj.options.ClipRatio);
                                    obj.models(k) = UpdateNetworks(obj.models(k),1,g,learningRate);
                                end
                                g             = dlfeval(@LossValueCritic, ...
                                    obj.models(k).online{2},batch.x(:,j),returns(j));
                                obj.models(k) = UpdateNetworks(obj.models(k),2,g,learningRate);
                            end
                        end
                        obj.replay{3}(k) = index(end);
                end
                if updateTargets
                    tau = obj.options.TargetRate;
                    for j = 1:numel(obj.models(k).target)
                        if ~isempty(obj.models(k).target{j})
                            obj.models(k).target{j} = dlupdate( ...
                                @(target,current)(1-tau)*target+tau*current, ...
                                obj.models(k).target{j},obj.models(k).online{j}.Learnables);
                        end
                    end
                end
            end
        end
    end
end

function actor = UpdateTRPO(actor,space,x,u,advantage,options)
%UpdateTRPO - Take a policy step subject to the KL constraint.
    oldPolicy          = extractdata(predict(actor,x));
    oldLog             = Policy(space,oldPolicy,u,[]);
    [oldLoss,gradient] = dlfeval(@SurrogateGradient,actor,x);
    g                  = ParameterVector(gradient);
    if sum(g.^2) < 1e-16
        return;
    end
    % Solve the damped KL system by conjugate gradients.
    direction = zeros(size(g),'single');
    residual  = g;
    search    = residual;
    squared   = residual'*residual;
    for j = 1:options.CGIterations
        product   = dlfeval(@HessianProduct,actor,x,search);
        curvature = search'*product;
        if curvature <= 0
            break;
        end
        coefficient = squared/curvature;
        direction   = direction+coefficient*search;
        residual    = residual-coefficient*product;
        nextSquared = residual'*residual;
        if nextSquared < 1e-10
            break;
        end
        search  = residual+(nextSquared/squared)*search;
        squared = nextSquared;
    end
    curvature = direction'*dlfeval(@HessianProduct,actor,x,direction);
    if curvature <= 0
        return;
    end
    step     = -sqrt(2*options.MaxKL/curvature)*direction;
    expected = -g'*step;
    if expected <= 0
        return;
    end
    oldLoss = double(extractdata(oldLoss));
    % Backtrack until the candidate meets the KL and improvement criteria.
    for j = 0:options.BacktrackSteps-1
        fraction   = 0.5^j;
        parameters = actor.Learnables;
        offset     = 0;
        for t = 1:height(parameters)
            count               = numel(parameters.Value{t});
            parameters.Value{t} = dlarray(reshape( ...
                fraction*step(offset+(1:count)),size(parameters.Value{t})));
            offset              = offset+count;
        end
        candidate     = dlupdate(@(value,change)value+change,actor,parameters);
        y             = extractdata(predict(candidate,x));
        [logp,kl]     = Policy(space,y,u,oldPolicy);
        candidateLoss = -mean(exp(logp-oldLog).*advantage);
        if isfinite(candidateLoss) && isfinite(kl) && ...
                kl <= options.MaxKL && oldLoss-candidateLoss >= 0.1*fraction*expected
            actor = candidate;
            return;
        end
    end

    function [loss,gradients] = SurrogateGradient(net,input)
        output    = stripdims(forward(net,input));
        logProb   = Policy(space,output,u,[]);
        loss      = -mean(exp(logProb-oldLog).*advantage,'all');
        gradients = dlgradient(loss,net.Learnables);
    end

    function result = HessianProduct(net,input,v)
        output         = stripdims(forward(net,input));
        [~,divergence] = Policy(space,output,u,oldPolicy);
        gradients      = dlgradient(divergence,net.Learnables,'EnableHigherDerivatives',true);
        dotProduct     = 0;
        first          = 1;
        for row = 1:height(gradients)
            grad       = gradients.Value{row};
            last       = first+numel(grad)-1;
            dotProduct = dotProduct+sum(grad.*reshape(v(first:last),size(grad)),'all');
            first      = last+1;
        end
        result = ParameterVector(dlgradient(dotProduct,net.Learnables))+options.TRPODamping*v;
    end

    function vector = ParameterVector(parameterTable)
        values = cellfun(@(value)reshape(extractdata(value),[],1), ...
            parameterTable.Value,'UniformOutput',false);
        vector = vertcat(values{:});
    end
end

function agentModels = CreateNetworks(state,agents)
%CreateNetworks - Infer input sizes and initialize each agent's networks.
    agentModels = repmat(struct('online',[],'target',[],'adam',[]),1,numel(state));
    for k = 1:numel(state)
        method     = agents{k,1};
        definition = agents{k,4};
        if isempty(definition)
            definition = struct('ActorHiddenSizes',[64 32],'CriticHiddenSizes',[256 128]);
        end

        if isstruct(definition)
            nState = numel(state{k});
            space  = agents{k,3};
            if isscalar(space)
                nAction = space;
            else
                nAction = size(space,1);
            end

            switch method
                case {'DQN','DDQN'}
                    online = {CreateMLP(nState,definition.CriticHiddenSizes,nAction)};

                case {'DDPG','TD3','SAC'}
                    nOutput = nAction;
                    if strcmp(method,'SAC')
                        nOutput = 2*nAction;
                    end
                    online = { ...
                        CreateMLP(nState,definition.ActorHiddenSizes,nOutput), ...
                        CreateMLP(nState+nAction,definition.CriticHiddenSizes,1)};
                    if ~strcmp(method,'DDPG')
                        online{3} = CreateMLP(nState+nAction,definition.CriticHiddenSizes,1);
                    end

                case {'PPO','TRPO'}
                    nOutput = nAction;
                    if ~isscalar(space)
                        nOutput = 2*nAction;
                    end
                    online = { ...
                        CreateMLP(nState,definition.ActorHiddenSizes,nOutput), ...
                        CreateMLP(nState,definition.CriticHiddenSizes,1)};
                otherwise
                    online = {};
            end
        elseif iscell(definition)
            online = definition;
        else
            online = num2cell(definition);
        end

        target = online;
        switch method
            case {'PPO','TRPO'}
                target = {};
            case 'SAC'
                % Align the target critics with their online indices.
                target = {[],online{2},online{3}};
        end

        % Store the two Adam moments and the update count for each network.
        adam = repmat({{[],[],0}},1,numel(online));
        if strcmp(method,'TRPO')
            adam{1} = {};
        end
        agentModels(k).online = online;
        agentModels(k).target = target;
        agentModels(k).adam   = adam;
    end
end

function model = UpdateNetworks(model,networkID,gradients,learningRate)
%UpdateNetworks - Apply an Adam step and store its optimizer state.
    state                                       = model.adam{networkID};
    state{3}                                    = state{3}+1;
    [model.online{networkID},state{1},state{2}] = adamupdate( ...
        model.online{networkID},gradients,state{1},state{2},state{3},learningRate);
    model.adam{networkID}                       = state;
end

function [logp,kl] = Policy(bounds,y,u,oldPolicy)
%Policy - Evaluate policy log probabilities and optionally KL(old || new).
    kl = [];
    if isscalar(bounds)
        logits = y-max(y,[],1);
        logAll = logits-log(sum(exp(logits),1));
        j      = sub2ind(size(y),double(u),1:size(u,2));
        logp   = logAll(j);
        if ~isempty(oldPolicy)
            old = oldPolicy-max(oldPolicy,[],1);
            old = old-log(sum(exp(old),1));
            kl  = mean(sum(exp(old).*(old-logAll),1));
        end
    else
        bounds     = single(bounds);
        d          = size(u,1);
        mu         = y(1:d,:);
        logStd     = min(max(y(d+1:2*d,:),-20),2);
        scale      = (bounds(:,2)-bounds(:,1))/2;
        normalized = 2*(u-bounds(:,1))./(bounds(:,2)-bounds(:,1))-1;
        z          = atanh(min(max(normalized,-1+1e-6),1-1e-6));
        jacobian   = 2*(log(2)-z-max(-2*z,0)-log(1+exp(-abs(2*z))));
        logp       = sum(-0.5*((z-mu).*exp(-logStd)).^2-logStd- ...
            0.5*log(2*pi)-jacobian-log(scale),1);
        if ~isempty(oldPolicy)
            oldMu  = oldPolicy(1:d,:);
            oldStd = min(max(oldPolicy(d+1:2*d,:),-20),2);
            % The common action transform leaves the KL divergence unchanged.
            kl = mean(sum(logStd-oldStd+ ...
                (exp(2*oldStd)+(oldMu-mu).^2)./(2*exp(2*logStd))-0.5,1));
        end
    end
end

function net = CreateMLP(nInput,hiddenSizes,nOutput)
%CreateMLP - Build a ReLU multilayer perceptron with a linear output.
    layers = featureInputLayer(nInput,'Normalization','none');

    for j = 1:numel(hiddenSizes)
        layers = [layers;
            fullyConnectedLayer(hiddenSizes(j));
            reluLayer];
    end

    net = dlnetwork([layers;fullyConnectedLayer(nOutput)]);
end

function gradients = LossDQN(model,batch,discount,doubleQ)
%LossDQN - Compute the Q-network gradient for DQN or DDQN.
    net = model.online{1};
    if doubleQ
        % Select the next action online and evaluate it with the target network.
        [~,a]     = max(extractdata(predict(net,batch.x2)),[],1);
        nextQ     = extractdata(predict(model.target{1},batch.x2));
        nextValue = nextQ(sub2ind(size(nextQ),a,1:size(batch.u,2)));
    else
        nextValue = max(extractdata(predict(model.target{1},batch.x2)),[],1);
    end
    target    = batch.r+discount*nextValue;
    q         = stripdims(forward(net,batch.x));
    j         = sub2ind(size(q),double(batch.u),1:size(batch.u,2));
    loss      = mean((q(j)-target).^2,'all');
    gradients = dlgradient(loss,net.Learnables);
end

function [gradients,target] = LossDDPG(model,batch,bounds,options,networkID,target)
%LossDDPG - Compute the actor or critic gradient for the deterministic policy.
    net    = model.online{networkID};
    bounds = single(bounds);
    if networkID == 1
        action = bounds(:,1)+(tanh(forward(net,batch.x))+1).*(bounds(:,2)-bounds(:,1))/2;
        loss   = -mean(forward(model.online{2},[batch.x;action]),'all');
    else
        y      = predict(model.target{1},batch.x2);
        nextU  = bounds(:,1)+(tanh(y)+1).*(bounds(:,2)-bounds(:,1))/2;
        nextQ  = extractdata(predict(model.target{2},[batch.x2;nextU]));
        target = batch.r+options.DiscountFactor*nextQ;
        q      = forward(net,[batch.x;dlarray(batch.u,'CB')]);
        loss   = mean((q-target).^2,'all');
    end
    gradients = dlgradient(loss,net.Learnables);
end

function [gradients,target] = LossTD3(model,batch,bounds,options,networkID,target)
%LossTD3 - Compute the actor or critic gradient with smoothed twin-critic targets.
    net    = model.online{networkID};
    bounds = single(bounds);
    if networkID == 1
        action = bounds(:,1)+(tanh(forward(net,batch.x))+1).*(bounds(:,2)-bounds(:,1))/2;
        loss   = -mean(forward(model.online{2},[batch.x;action]),'all');
    else
        if isempty(target)
            scale  = (bounds(:,2)-bounds(:,1))/2;
            y      = predict(model.target{1},batch.x2);
            nextU  = extractdata(bounds(:,1)+(tanh(y)+1).*scale);
            noise  = options.TargetNoise*randn(size(nextU),'single');
            noise  = min(max(noise,-options.NoiseClip),options.NoiseClip).*scale;
            nextU  = dlarray(min(max(nextU+noise,bounds(:,1)),bounds(:,2)),'CB');
            q1     = extractdata(predict(model.target{2},[batch.x2;nextU]));
            q2     = extractdata(predict(model.target{3},[batch.x2;nextU]));
            target = batch.r+options.DiscountFactor*min(q1,q2);
        end
        q    = forward(net,[batch.x;dlarray(batch.u,'CB')]);
        loss = mean((q-target).^2,'all');
    end
    gradients = dlgradient(loss,net.Learnables);
end

function [gradients,target] = LossSAC(model,batch,bounds,options,networkID,target)
%LossSAC - Compute the actor or critic gradient for a squashed Gaussian policy.
    net   = model.online{networkID};
    alpha = options.EntropyWeight;
    if networkID == 1 || isempty(target)
        input = batch.x2;
        if networkID == 1
            input = batch.x;
        end
        y       = stripdims(forward(model.online{1},input));
        d       = size(batch.u,1);
        mu      = y(1:d,:);
        logStd  = min(max(y(d+1:2*d,:),-20),2);
        noise   = randn(size(mu),'single');
        z       = mu+exp(logStd).*noise;
        bounds  = single(bounds);
        scale   = (bounds(:,2)-bounds(:,1))/2;
        sampled = dlarray(bounds(:,1)+(tanh(z)+1).*scale,'CB');
        % Correct the log density for tanh and scaling to the action bounds.
        jacobian = 2*(log(2)-z-max(-2*z,0)-log(1+exp(-abs(2*z))));
        logp     = sum(-0.5*noise.^2-logStd-0.5*log(2*pi)- ...
            jacobian-log(scale),1);
        if networkID == 1
            q1   = stripdims(forward(model.online{2},[input;sampled]));
            q2   = stripdims(forward(model.online{3},[input;sampled]));
            loss = mean(alpha*logp-min(q1,q2),'all');
        else
            q1     = extractdata(predict(model.target{2},[input;sampled]));
            q2     = extractdata(predict(model.target{3},[input;sampled]));
            target = batch.r+options.DiscountFactor* ...
                (min(q1,q2)-alpha*extractdata(logp));
        end
    end
    if networkID ~= 1
        q    = forward(net,[batch.x;dlarray(batch.u,'CB')]);
        loss = mean((q-target).^2,'all');
    end
    gradients = dlgradient(loss,net.Learnables);
end

function gradients = LossPPO(net,space,x,u,oldLog,advantage,clipRatio)
%LossPPO - Compute the gradient of the clipped policy objective.
    logp      = Policy(space,stripdims(forward(net,x)),u,[]);
    ratio     = exp(logp-oldLog);
    clipped   = min(max(ratio,1-clipRatio),1+clipRatio);
    loss      = -mean(min(ratio.*advantage,clipped.*advantage),'all');
    gradients = dlgradient(loss,net.Learnables);
end

function gradients = LossValueCritic(net,x,returns)
    gradients = dlgradient(mean((forward(net,x)-returns).^2,'all'),net.Learnables);
end

function reward = RewardMeanGain(varargin)
%RewardMeanGain - Reward a decrease in the mean of the first objective.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateObjMean(varargin{:});
    value   = value(1);
    reward  = history-value;
    history = value;
end

function reward = RewardBestGain(varargin)
%RewardBestGain - Reward a decrease in the best value of the first objective.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateObjBest(varargin{:});
    value   = value(1);
    reward  = history-value;
    history = value;
end

function reward = RewardBestSign(varargin)
%RewardBestSign - Return the sign of the improvement in the best first objective.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateObjBest(varargin{:});
    value   = value(1);
    reward  = sign(history-value);
    history = value;
end

function reward = RewardMOAvgGain(varargin)
%RewardMOAvgGain - Reward mean objective improvements scaled by the first observed ranges.
%   The first observed ranges define the normalization for the run.
    persistent history scale
    if nargin == 0
        history = 0;
        scale   = [];
        reward  = 0;
        return;
    end
    Population = varargin{end};
    F          = Population.objs;
    value      = mean(F,1);
    if isempty(scale)
        scale = max(max(F,[],1)-min(F,[],1),1e-12);
    end
    reward  = mean((history-value)./scale);
    history = value;
end

function reward = RewardMOIdealGain(varargin)
%RewardMOIdealGain - Reward ideal point improvements scaled by the first observed ranges.
%   The first observed ranges define the normalization for the run.
    persistent history scale
    if nargin == 0
        history = 0;
        scale   = [];
        reward  = 0;
        return;
    end
    Population = varargin{end};
    F          = Population.objs;
    value      = min(F,[],1);
    if isempty(scale)
        scale = max(max(F,[],1)-min(F,[],1),1e-12);
    end
    reward  = mean((history-value)./scale);
    history = value;
end

function reward = RewardNDRatioGain(varargin)
%RewardNDRatioGain - Reward an increase in the nondominated fraction.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateNDRatio(varargin{:});
    reward  = value-history;
    history = value;
end

function reward = RewardHVGain(varargin)
%RewardHVGain - Reward feasible hypervolume gain against a fixed reference point.
%   The first observed population defines a fixed reference point.
    persistent history reference
    if nargin == 0
        history   = 0;
        reference = [];
        reward    = 0;
        return;
    end
    Population = varargin{end};
    F          = Population.objs;
    if isempty(reference)
        reference = max(F,[],1) + 0.1*max(max(F,[],1)-min(F,[],1),1);
    end
    F       = unique(F(all(Population.cons <= 0,2) & all(F < reference,2),:),'rows');
    value   = BoxVolume(F,reference);
    reward  = value-history;
    history = value;

    function volume = BoxVolume(points,ref)
    %BoxVolume - Compute the exact union volume by recursive slicing.
        if isempty(points)
            volume = 0;
            return;
        end
        if isscalar(ref)
            volume = ref-min(points(:,1));
            return;
        end
        volume = 0;
        edges  = [unique(points(:,1));ref(1)];
        for j = 1:numel(edges)-1
            active = points(points(:,1) <= edges(j),2:end);
            volume = volume + (edges(j+1)-edges(j))* ...
                BoxVolume(active,ref(2:end));
        end
    end
end

function reward = RewardCVMeanGain(varargin)
%RewardCVMeanGain - Reward a decrease in mean total constraint violation.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateCVMean(varargin{:});
    reward  = history-value;
    history = value;
end

function reward = RewardCVMaxGain(varargin)
%RewardCVMaxGain - Reward a decrease in maximum total constraint violation.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateCVMax(varargin{:});
    reward  = history-value;
    history = value;
end

function reward = RewardFeasibleGain(varargin)
%RewardFeasibleGain - Reward an increase in the feasible fraction.
    persistent history
    if nargin == 0
        history = 0;
        reward  = 0;
        return;
    end
    value   = StateFeasibleRate(varargin{:});
    reward  = value-history;
    history = value;
end


function s = StateProgress(varargin)
%StateProgress - Return the fraction of the evaluation budget used.
    Problem = varargin{1};
    s       = Problem.FE / Problem.maxFE;
end

function s = StateObjBest(varargin)
%StateObjBest - Return the population minimum for each objective.
    s = min(varargin{end}.objs,[],1);
end

function s = StateObjMean(varargin)
%StateObjMean - Return the population mean for each objective.
    s = mean(varargin{end}.objs,1);
end

function s = StateObjStd(varargin)
%StateObjStd - Return the population standard deviation for each objective.
    s = std(varargin{end}.objs,1,1);
end

function s = StateObjRange(varargin)
%StateObjRange - Return the maximum minus the minimum for each objective.
    F = varargin{end}.objs;
    s = max(F,[],1) - min(F,[],1);
end

function s = StateDecDiversity(Problem,Population)
%StateDecDiversity - Return the mean pairwise distance divided by the search box diagonal.
    X = Population.decs;
    n = size(X,1);
    s = 0;

    for i = 1:n-1
        s = s + sum(sqrt(sum((X(i+1:end,:)-X(i,:)).^2,2)));
    end

    s = 2*s / max(n*(n-1),1) / max(norm(Problem.upper-Problem.lower),eps);
end

function s = StateDecDiameter(Problem,Population)
%StateDecDiameter - Return the maximum pairwise distance divided by the search box diagonal.
    X = Population.decs;
    s = 0;

    for i = 1:size(X,1)-1
        s = max(s,max(sum((X(i+1:end,:)-X(i,:)).^2,2)));
    end

    s = sqrt(s) / max(norm(Problem.upper-Problem.lower),eps);
end

function s = StateFitDist(varargin)
%StateFitDist - Correlate each objective with distance to its best solution.
%   Return zero for a constant objective or distance vector.
    Population = varargin{end};
    X          = Population.decs;
    F          = Population.objs;
    s          = zeros(1,size(F,2));

    for j = 1:size(F,2)
        [~,best] = min(F(:,j));
        d        = sqrt(sum((X-X(best,:)).^2,2));

        f     = F(:,j) - mean(F(:,j));
        d     = d - mean(d);
        scale = norm(f)*norm(d);

        if scale > 0
            s(j) = (f'*d)/scale;
        end
    end
end

function s = StateNDRatio(varargin)
%StateNDRatio - Return the nondominated fraction using objective values.
    s = mean(NDSort(varargin{end}.objs,1) == 1);
end

function s = StateFeasibleRate(varargin)
%StateFeasibleRate - Return the fraction of solutions satisfying all constraints.
    s = mean(all(varargin{end}.cons <= 0,2));
end

function s = StateCVMean(varargin)
%StateCVMean - Return the mean total positive constraint violation.
    s = mean(sum(max(varargin{end}.cons,0),2));
end

function s = StateCVMax(varargin)
%StateCVMax - Return the maximum total positive constraint violation.
    s = max(sum(max(varargin{end}.cons,0),2));
end