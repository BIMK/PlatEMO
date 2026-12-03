function [OffDec,OffMask] = MASSRSparsePVFV(Problem,ParentDec,ParentMask,pv,fv,stage,group)
% PV/FV-guided crossover and mutation of the masks

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    [N,D]   = size(ParentMask);
    N       = N/2;
    first   = ParentMask(1:N,:);
    second  = ParentMask(N+1:end,:);
    OffMask = first;
    % Each offspring uses one sampled variable group in both update phases
    scale = 0.8+0.2*(group(randi(D,1,N))==1);

    %% Crossover guided by PV
    for i = 1 : N
        weights = scale(i)*pv;
        if rand < 0.5
            index = find(first(i,:)&~second(i,:));
            index = index(TS(-weights(index)));
            OffMask(i,index) = false;
        else
            index = find(~first(i,:)&second(i,:));
            index = index(TS(weights(index)));
            OffMask(i,index) = true;
        end
    end

    %% Mutation guided by PV and FV
    for i = 1 : N
        weights = scale(i)*pv;
        spread  = scale(i)*fv;
        if rand < 1-scale(i)*stage
            index = find(OffMask(i,:)~=(spread>0));
            if rand < 0.5
                index = index(TS(-spread(index)));
                OffMask(i,index) = true;
            else
                index = index(TS(spread(index)));
                OffMask(i,index) = false;
            end
        elseif rand < 0.5
            index = find(OffMask(i,:));
            index = index(TS(-weights(index)));
            OffMask(i,index) = false;
        else
            index = find(~OffMask(i,:));
            index = index(TS(weights(index)));
            OffMask(i,index) = true;
        end
    end

    %% Variation of the latent decisions
    if any(Problem.encoding~=4)
        OffDec = OperatorGAhalf(Problem,ParentDec);
        OffDec(:,Problem.encoding==4) = 1;
    else
        OffDec = ones(N,D);
    end
end

function index = TS(pv)
% Select a mask bit when the crossover or mutation candidate set is nonempty
    if isempty(pv)
        index = [];
    else
        index = TournamentSelection(2,1,pv);
    end
end