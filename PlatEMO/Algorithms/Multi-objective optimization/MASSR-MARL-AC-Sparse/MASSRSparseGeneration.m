function [Population,run,Offspring] = MASSRSparseGeneration(Problem,Population,run,action,count)
% Apply variable guidance, population sizing, operator choice, and parameter control

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    %% Select parents and update one GA parameter
    mating  = TournamentSelection(2,2*count,run.Fitness);
    control = double(action{4});
    focus   = min(3,floor(3*control)+1);
    x       = 2*(3*control-focus+1)-1;
    switch focus
        case 1
            target = min(1+0.2*x,1);
        case 2
            target = min(20*exp(0.8*x),40);
        case 3
            target = 20*exp(x);
    end
    run.parameters(focus) = 0.8*run.parameters(focus)+0.2*target;

    %% Construct the variable-guiding fitness
    switch action{1}
        case 1
            fitness = run.variableFitness;
        case 2
            fitness = sum(~run.Mask,1);
        case 3
            fitness = rand(1,Problem.D);
    end

    %% Update the SV, PV, and FV statistics
    stage = Problem.FE/Problem.maxFE;
    elite = run.Fitness < 1;
    if stage < 0.618
        run.fv = std(run.Dec(elite,:),0,1);
        binary = Problem.encoding==4;
        run.fv(binary) = sum(run.Mask(elite,binary),1);
    end
    number = sum(elite);
    run.sv = (run.previousCount*run.sv+sum(run.Mask(elite,:),1))/(run.previousCount+number);
    run.previousCount = number;
    if stage < 0.618
        run.pv = run.pv.*(1-run.sv)*sqrt(stage)+run.pv;
    end

    %% Generate offspring and perform environmental selection
    [OffDec,OffMask] = MASSRMARLACSparseOperator(Problem,run.Dec(mating,:),run.Mask(mating,:),fitness,run.Mask,action{3},run.memory,run.sv,run.pv,run.fv,stage,run.parameters);
    Offspring        = Problem.Evaluation(OffDec.*OffMask);
    N                = ceil(Problem.N*(1+double(action{2})));
    [Population,run.Dec,run.Mask,run.Fitness] = MASSRSparseSelection([Population,Offspring],[run.Dec;OffDec],[run.Mask;OffMask],N);
    run.memory       = [run.memory;action{1}];
    run.memory       = run.memory(max(1,end-49):end);
end