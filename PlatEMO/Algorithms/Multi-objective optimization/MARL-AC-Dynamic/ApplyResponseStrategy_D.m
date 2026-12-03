function Population = ApplyResponseStrategy_D(Problem, Population, actionID, history, severity)
% Retain diverse solutions, transfer historical decisions, and partially restart

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N     = numel(Population);
    D     = Problem.D;
    lower = Problem.lower;
    upper = Problem.upper;
    span  = upper-lower;
    span(span < 1e-12) = 1;

    % Retained fraction, transfer step, noise scale, and restart fraction
    settings = [0.70 0.45 0.020 0; 0.50 0.85 0.035 0;
                0.30 1.25 0.060 0; 0.20 1.00 0.050 0.30];
    param      = settings(actionID,:);
    remainNum  = min(N,max(2,round(param(1)*N)));
    remainPop  = Population(~DynamicTruncation(Population.objs,N-remainNum));
    restartNum = min(round(param(4)*N),N-remainNum);
    shiftNum   = N-remainNum-restartNum;
    remainDecs = remainPop.decs;
    histDecs   = history.decs{history.count};
    CR         = mean(remainDecs,1);
    CA         = mean(histDecs,1);
    % Historical drift
    if history.count >= 2
        drift = history.decCenters{history.count} - history.decCenters{history.count-1};
    else
        drift = zeros(1, D);
    end

    % Main transfer direction
    dir1 = CA - CR;
    dir2 = drift;
    if norm(dir1) < 1e-12
        dir1 = zeros(1, D);
    else
        dir1 = dir1 ./ (norm(dir1) + 1e-12);
    end
    if norm(dir2) < 1e-12
        dir2 = zeros(1, D);
    else
        dir2 = dir2 ./ (norm(dir2) + 1e-12);
    end

    direction = 0.65 * dir1 + 0.35 * dir2;
    if norm(direction) < 1e-12
        direction = randn(1, D);
    end
    direction = direction ./ (norm(direction) + 1e-12);

    stepScale = param(2) * (0.08 + 0.42 * severity);
    moveVec   = stepScale * mean(span) * direction;

    if shiftNum > 0
        sourceDecs = [remainDecs(randi(size(remainDecs,1),round(shiftNum/2),1),:);
                      histDecs(randi(size(histDecs,1),floor(shiftNum/2),1),:)];
        sourceDecs = sourceDecs(randperm(shiftNum),:);
        noiseSigma = param(3) * (0.6 + severity) .* span;
        shiftDecs  = sourceDecs + repmat(moveVec, shiftNum, 1) + ...
                     randn(shiftNum, D) .* repmat(noiseSigma, shiftNum, 1);
        shiftDecs  = min(max(shiftDecs,lower),upper);
        newPop1    = Problem.Evaluation(shiftDecs);
    else
        newPop1 = [];
    end

    if restartNum > 0
        newPop2 = Problem.Initialization(restartNum);
    else
        newPop2 = [];
    end

    Population = [remainPop, newPop1, newPop2];
end