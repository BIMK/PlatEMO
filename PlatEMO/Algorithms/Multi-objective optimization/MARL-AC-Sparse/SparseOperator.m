function [OffDec,OffMask] = SparseOperator(Problem,ParentDec,ParentMask,Fitness,Mask,operatorType,Memory,sv,pv,fv,delta,paramCtrl)

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    [N,~]       = size(ParentDec);
    Parent1Dec  = ParentDec(1:floor(end/2),:);
    Parent2Dec  = ParentDec(floor(end/2)+1:floor(end/2)*2,:);
    Parent1Mask = ParentMask(1:floor(end/2),:);
    Parent2Mask = ParentMask(floor(end/2)+1:floor(end/2)*2,:);
    
    VaryGroup = kmeans(Fitness',2)';
    MaxGroup  = max(VaryGroup);
    
    %% Crossover and mutation for dec
    if any(Problem.encoding~=4)
        switch operatorType
            case 1 % GLP_GA (original)
                OffDec = SparseGLP(Problem,Parent1Dec,Parent2Dec,4,paramCtrl);
    
                %% Crossover for mask
                OffMask = Parent1Mask;
                for i = 1 : N/2
                    SelectedGroup = randi(MaxGroup,1);
                    index = xor(Parent1Mask(i,:),Parent2Mask(i,:));
                    if rand < 0.5
                        index = (SelectedGroup == VaryGroup) & index;
                        OffMask(i,index) = 0;
                    else
                        index = (SelectedGroup == VaryGroup) & index;
                        OffMask(i,index) = 1;
                    end
                end
    
                for i = 1 : N/2
                    recent_fitness = Memory(max(end-10,1):end);
                    fitness_diversity = max(1,length(unique(recent_fitness)));
                    mutation_prob = (100*mean(Mask,'all'))/(Problem.D * (fitness_diversity)^2 + eps);
    
                    if rand < 0.5
                        index = rand(1,Problem.D) < mutation_prob;
                        OffMask(i,index) = 0;
                    else
                        index = rand(1,Problem.D) < mutation_prob;
                        OffMask(i,index) = 1;
                    end
                end
            case 2
                [OffDec,OffMask] = SparsePVFV(Problem,ParentDec,ParentMask,pv,fv,delta,VaryGroup);
                return;
            case 3 
                [OffDec,OffMask] = SparseSV(Problem,ParentDec,ParentMask,sv,VaryGroup);
                return;
        end
        OffDec(:,Problem.encoding==4) = 1;
    else
        OffDec  = ones(size(Parent1Dec));
        OffMask = Parent1Mask;
    end
end