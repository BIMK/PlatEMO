function [OffDec,OffMask] = MASSRSparseSV(Problem,ParentDec,ParentMask,sv,group)
% SV-guided exchange and mutation of mask bits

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
    scale   = 0.8+0.2*(group(randi(D,1,N))==1);

    %% Exchange parental mask bits using activation frequencies
    for i = 1 : N
        index = find(first(i,:)~=second(i,:));
        OffMask(i,:) = Exchange(OffMask(i,:),index,scale(i)*sv);
    end

    %% Mutate mask bits using activation frequencies
    mutation = rand(N,D)<1/D;
    for i = 1 : N
        OffMask(i,:) = Exchange(OffMask(i,:),find(mutation(i,:)),scale(i)*sv);
    end

    %% Variation of the latent decisions
    if any(Problem.encoding~=4)
        OffDec = OperatorGAhalf(Problem,ParentDec);
        OffDec(:,Problem.encoding==4) = 1;
    else
        OffDec = ones(N,D);
    end
end

function mask = Exchange(mask,index,sv)
% Activate inactive variables with SV and deactivate active ones with 1-SV
    probability    = sv(index);
    probability(mask(index)) = 1-probability(mask(index));
    selected       = index(rand(1,numel(index))<probability);
    mask(selected) = ~mask(selected);
end