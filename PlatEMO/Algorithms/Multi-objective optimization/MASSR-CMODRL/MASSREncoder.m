classdef MASSREncoder < handle
% Self-supervised population encoder with one 16-dimensional state per agent

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    properties(SetAccess = private)
        Model                 % Shared backbone and agent-specific readouts
        Ready = false         % Whether representation training is complete
    end
    properties(Access = private)
        Roles                 % Six guidance indices for each agent
        Observations = {}     % Early population observations
        Guidance              % Role-specific supervision targets
    end
    methods
        %% Initialize the shared backbone and agent heads
        function obj = MASSREncoder(dimension,roles)
            K            = size(roles,2);
            obj.Roles    = roles;
            obj.Guidance = zeros(6,K,0);
            P.phi        = MASSREncoder.network([dimension,32]);
            P.score      = MASSREncoder.network([32,1]);
            P.psi        = MASSREncoder.network([32,32,32]);
            P.head       = cell(1,K);
            P.projection = cell(1,K);
            P.guidance   = cell(1,K);
            for k = 1 : K
                P.head{k} = struct('q',(2*rand(32,1)-1)*sqrt(6/33), ...
                    'W',(2*rand(16,32)-1)*sqrt(6/48),'b',zeros(16,1));
                P.projection{k} = MASSREncoder.network([16,16,16]);
                P.guidance{k}   = MASSREncoder.network([16,6]);
            end
            obj.Model = dlupdate(@dlarray,P);
        end

        %% Collect observations during random configuration
        function collect(obj,X,G)
            obj.Observations{end+1} = X;
            obj.Guidance(:,:,end+1) = G(obj.Roles);
        end

        %% Train the representation once
        function fit(obj)
            X         = obj.Observations;
            average   = [];
            squared   = [];
            iteration = 0;
            for epoch = 1 : 40
                alpha = exp(-3*(epoch-1)/39);
                order = randperm(numel(X));
                first = 1;
                while first <= numel(order)
                    count = min(32,numel(order)-first+1);
                    % Each contrastive minibatch contains at least two observations
                    if numel(order)-first+1-count == 1
                        count = count-1;
                    end
                    ids          = order(first:first+count-1);
                    views        = [X(ids),cellfun(@MASSREncoder.augment,X(ids),'UniformOutput',false),cellfun(@MASSREncoder.augment,X(ids),'UniformOutput',false)];
                    [~,gradient] = dlfeval(@MASSREncoder.objective,obj.Model,views,obj.Guidance(:,:,ids),alpha);
                    iteration    = iteration+1;
                    [obj.Model,average,squared] = adamupdate(obj.Model,gradient,average,squared,iteration,1e-3);
                    first = first+count;
                end
            end

            % Retain only the frozen backbone and state readouts
            obj.Model        = rmfield(obj.Model,{'projection','guidance'});
            obj.Observations = {};
            obj.Guidance     = [];
            obj.Roles        = [];
            obj.Ready        = true;
        end

        %% Encode the population for all agents
        function state = encode(obj,X)
            T     = MASSREncoder.tokens(obj.Model,X);
            S     = cellfun(@(head)MASSREncoder.readout(head,T),obj.Model.head,'UniformOutput',false);
            state = extractdata(cat(2,S{:}));
        end
    end
    methods(Static)
        function [loss,gradient] = objective(P,views,target,alpha)
        % Combine contrastive learning with role-specific guidance
            B      = numel(views)/3;
            tokens = cellfun(@(X)MASSREncoder.tokens(P,X),views,'UniformOutput',false);
            loss   = dlarray(0);
            for k = 1 : numel(P.head)
                states = cellfun(@(T)MASSREncoder.readout(P.head{k},T),tokens,'UniformOutput',false);
                S      = cat(2,states{:});

                % InfoNCE loss between the two augmented views
                Z      = MASSREncoder.forward(P.projection{k},S(:,B+1:end));
                Z      = Z./sqrt(max(sum(Z.^2,1),1e-24));
                logits = (Z'*Z)/0.2;
                logits(1:2*B+1:end) = -inf;
                paired   = sub2ind([2*B,2*B],1:2*B,[B+1:2*B,1:B]);
                maximum  = max(logits,[],2);
                contrast = mean(maximum+log(sum(exp(logits-maximum),2))-logits(paired)');

                % Guidance loss on the original population
                residual = MASSREncoder.forward(P.guidance{k},S(:,1:B))-reshape(target(:,k,:),6,B);
                loss     = loss+(1-alpha)*contrast+alpha*mean(residual.^2,'all');
            end
            gradient = dlgradient(loss,P);
        end
    end
    methods(Static, Access = private)
        function net = network(widths)
        % Initialize fully connected layers with Glorot weights
            net.W = cell(1,numel(widths)-1);
            net.b = cell(size(net.W));
            for k = 1 : numel(net.W)
                net.W{k} = (2*rand(widths(k+1),widths(k))-1)*sqrt(6/(widths(k)+widths(k+1)));
                net.b{k} = zeros(widths(k+1),1);
            end
        end

        function X = forward(net,X)
        % Apply ReLU to hidden layers and keep the output layer linear
            for k = 1 : numel(net.W)
                X = net.W{k}*X+net.b{k};
                if k < numel(net.W)
                    X = max(X,0);
                end
            end
        end

        function T = tokens(P,X)
        % Construct representative tokens with population attention
            % Canonical ordering makes the readout invariant to individual permutations
            X         = sortrows(X')';
            H         = max(MASSREncoder.forward(P.phi,X),0);
            weights   = MASSREncoder.softmax(MASSREncoder.forward(P.score,H));
            distance  = pdist2(X',X');
            [~,order] = sortrows([-sum(distance,2),X']);
            index     = order(1:min(12,numel(order)));
            T         = MASSREncoder.forward(P.psi,H(:,index).*weights(index));
        end

        function state = readout(head,T)
        % Aggregate the shared tokens with an agent-specific attention query
            weights = MASSREncoder.softmax(head.q'*T);
            state   = head.W*(T*weights')+head.b;
        end

        function weights = softmax(x)
        % Normalize attention scores
            weights = exp(x-max(x,[],2));
            weights = weights./sum(weights,2);
        end

        function X = augment(X)
        % Subsample individuals, perturb features, and randomly drop entries
            N = size(X,2);
            X = X(:,randperm(N,min(N,max(12,ceil(0.85*N)))));
            X = X+0.03*(std(X,0,2)+1e-6).*randn(size(X));
            X = min(max(X.*(rand(size(X))>=0.05),0),1);
        end
    end
end