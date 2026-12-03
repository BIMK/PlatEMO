function [Population,run] = MASSRSparseInitialization(Problem)
% Estimate variable fitness and initialize the masked population

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    %% Evaluate single-variable probes
    if any(Problem.encoding==1)
        samples = Problem.lower+lhsdesign(5,Problem.D).*(Problem.upper-Problem.lower);
    else
        samples = ones(1,Problem.D);
    end
    run.variableFitness = zeros(1,Problem.D);
    Temp  = [];
    TDec  = [];
    TMask = false(0,Problem.D);
    for i = 1 : size(samples,1)
        Dec   = repmat(samples(i,:),Problem.D,1);
        Mask  = eye(Problem.D)>0;
        P     = Problem.Evaluation(Dec.*Mask);
        run.variableFitness = run.variableFitness+sum(P.objs,2)';
        Temp  = [Temp,P];
        TDec  = [TDec;Dec];
        TMask = [TMask;Mask];
    end
    if size(samples,1) > 1
        selected = randperm(numel(Temp));
        selected = selected(1:Problem.D);
        Temp     = Temp(selected);
        TDec     = TDec(selected,:);
        TMask    = TMask(selected,:);
    end

    %% Generate the initial latent decisions and masks
    Dec = Problem.lower+rand(Problem.N,Problem.D).*(Problem.upper-Problem.lower);
    Dec(:,Problem.encoding==4) = 1;
    Mask = false(Problem.N,Problem.D);
    for i = 1 : Problem.N
        Mask(i,TournamentSelection(2,ceil(rand*Problem.D),run.variableFitness)) = true;
    end
    P = Problem.Evaluation(Dec.*Mask);
    [Population,run.Dec,run.Mask,run.Fitness] = MASSRSparseSelection([Temp,P],[TDec;Dec],[TMask;Mask],Problem.N);
    run.memory        = [];
    run.sv            = 0.5*ones(1,Problem.D);
    run.pv            = run.sv;
    run.fv            = zeros(1,Problem.D);
    run.parameters    = [1,20,20];
    run.previousCount = 0;
end