function [OffDec,OffMask] = MASSRMARLACSparseOperator(Problem,ParentDec,ParentMask,Fitness,Mask,operator,Memory,sv,pv,fv,stage,parameters)
% GLP-GA, PV/FV-guided variation, and SV-guided variation of MARL-AC-Sparse

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    %% Split parents and group variables by their guiding fitness
    N           = size(ParentDec,1)/2;
    Parent1Dec  = ParentDec(1:N,:);
    Parent2Dec  = ParentDec(N+1:end,:);
    Parent1Mask = ParentMask(1:N,:);
    Parent2Mask = ParentMask(N+1:end,:);
    group       = kmeans(Fitness',2)';

    %% Generate latent decisions and sparse masks
    switch operator
        case 1
            % GLP-GA: grouped real variation and mask crossover
            if any(Problem.encoding~=4)
                OffDec = MASSRSparseGLP(Problem,Parent1Dec,Parent2Dec,4,parameters);
            else
                OffDec = ones(N,Problem.D);
            end
            OffMask = Parent1Mask;
            for i = 1 : N
                selected = randi(max(group));
                index    = xor(Parent1Mask(i,:),Parent2Mask(i,:)) & group==selected;
                OffMask(i,index) = rand>=0.5;
            end

            % Adapt mask mutation to recent guiding-strategy diversity
            recent      = Memory(max(end-10,1):end);
            diversity   = max(1,numel(unique(recent)));
            probability = 100*mean(Mask(:))/(Problem.D*diversity^2);
            for i = 1 : N
                value = rand>=0.5;
                index = rand(1,Problem.D)<probability;
                OffMask(i,index) = value;
            end
            OffDec(:,Problem.encoding==4) = 1;
        case 2
            [OffDec,OffMask] = MASSRSparsePVFV(Problem,ParentDec,ParentMask,pv,fv,stage,group);
        case 3
            [OffDec,OffMask] = MASSRSparseSV(Problem,ParentDec,ParentMask,sv,group);
    end
end