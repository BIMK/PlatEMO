function [X,G] = MASSRFeatures(Population,Problem,previous,improvement,stagnation,replacement)
% Normalized observations and auxiliary targets for MASSR training

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    %% Normalize decisions and objectives
    span = Problem.upper-Problem.lower;
    Dec  = (Population.decs-Problem.lower)./span;
    raw  = Population.objs;
    Obj  = (raw-min(raw,[],1))./max(max(raw,[],1)-min(raw,[],1),1e-12);
    X    = [Dec,Obj]';
    % Guidance targets are only needed during representation training.
    if nargout < 2
        return;
    end

    %% Describe progress, quality, and population diversity
    N            = size(Dec,1);
    pairs        = N*(N-1)/2;
    progress     = Problem.FE/Problem.maxFE;
    improvement  = 0.5+0.5*tanh(5*improvement);
    ratio        = mean(NDSort(raw,1)==1);
    objDiversity = sum(pdist(Obj))/pairs/sqrt(Problem.M);
    objSpread    = mean(std(Obj,0,1));
    decDiversity = sum(pdist(Dec))/pairs/sqrt(Problem.D);
    decSpread    = mean(std(Dec,0,1));
    distance     = pdist2(Obj,Obj);
    distance(1:N+1:end) = inf;
    nearest      = min(distance,[],2);
    uniformity   = 1/(1+std(nearest)/(mean(nearest)+1e-12));

    %% Measure changes between consecutive populations
    last          = (previous.decs-Problem.lower)./span;
    distance      = pdist2(Dec,last);
    movement      = 0.5*(mean(min(distance,[],2))+mean(min(distance,[],1)))/sqrt(Problem.D);
    old           = previous.objs;
    lo            = min(raw,[],1); oldLo = min(old,[],1);
    hi            = max(raw,[],1); oldHi = max(old,[],1);
    frontMovement = 0.5*mean(abs(lo-oldLo)./(abs(lo)+abs(oldLo)+1e-12)) + 0.5*mean(abs(hi-oldHi)./(abs(hi)+abs(oldHi)+1e-12));

    %% Pack the twelve guidance targets
    % 1-6: progress, improvement, nondominated ratio, objective diversity,
    %      objective uniformity, and objective spread
    % 7-12: decision diversity, decision spread, population movement,
    %       stagnation, replacement ratio, and objective-bound movement
    G = [progress;improvement;ratio;objDiversity;uniformity;objSpread; ...
         decDiversity;decSpread;movement;stagnation;replacement;frontMovement];
    G = min(max(G,0),1);
end