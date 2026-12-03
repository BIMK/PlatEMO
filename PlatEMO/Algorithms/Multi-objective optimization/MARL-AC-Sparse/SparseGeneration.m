function [Population,run] = SparseGeneration(Problem,Population,run,action)
% Configure and execute one generation of sparse search

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    mating         = TournamentSelection(2,2*Problem.N,run.Fitness);
    fitnessAction  = action{1};
    operatorAction = action{3};
    ratio          = action{2};
    control        = action{4};

    % Smoothly update one of the three GA parameters.
    focus = min(3,floor(control*3)+1);
    x     = 2*(control*3-focus+1)-1;
    switch focus
        case 1
            target = min(max(1+0.2*x,0.6),1);
        case 2
            target = min(max(20*exp(0.8*x),2),40);
        case 3
            target = min(max(20*exp(x),5),60);
    end
    run.parameters(focus) = 0.8*run.parameters(focus)+0.2*target;

    switch fitnessAction
        case 1
            fitness = run.variableFitness;
        case 2
            fitness = sum(run.Mask==0);
        case 3
            fitness = rand(1,Problem.D);
    end

    stage = Problem.FE/Problem.maxFE;
    elite = run.Fitness < 1;
    if stage < 0.618
        run.fv = std(run.Dec(elite,:),0,1);
        binary = Problem.encoding==4;
        run.fv(binary) = sum(run.Mask(elite,binary),1);
    end
    eliteMask = run.Mask(elite,:);
    count     = size(eliteMask,1);
    if count > 0
        run.sv = (run.previousCount*run.sv+sum(eliteMask,1))/(run.previousCount+count);
        run.previousCount = count;
    end
    if stage < 0.618
        run.pv = run.pv.*(1-run.sv)*sqrt(stage)+run.pv;
    end

    [offDec,offMask] = SparseOperator(Problem,run.Dec(mating,:),run.Mask(mating,:),fitness,run.Mask,operatorAction,run.memory,run.sv,run.pv,run.fv,stage,run.parameters);
    offspring        = Problem.Evaluation(offDec.*offMask);
    sizeLimit        = min(2*Problem.N,max(Problem.N,ceil(Problem.N*(1+ratio))));
    [Population,run.Dec,run.Mask,run.Fitness] = SparseSelection([Population,offspring],[run.Dec;offDec],[run.Mask;offMask],sizeLimit);
    run.memory = [run.memory;fitnessAction];
    run.memory = run.memory(max(1,end-49):end);
end