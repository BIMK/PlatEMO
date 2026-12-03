function child = MASSRMAMOEADOperator(Problem,current,parents,operator,F)
% Retain the four mutation formulas; use PlatEMO for DE and polynomial mutation.

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    switch operator
        case 1
            base = current;
            a    = parents(1,:);
            b    = parents(2,:);
        case 2
            base = current+F*(parents(1,:)-parents(2,:));
            a    = parents(3,:);
            b    = parents(4,:);
        case 3
            base = current+0.5*(current-parents(1,:))+F*(parents(2,:)-parents(3,:));
            a    = parents(4,:);
            b    = parents(5,:);
        case 4
            base = current+0.5*(current-parents(1,:));
            a    = parents(2,:);
            b    = parents(3,:);
    end
    Dec   = OperatorDE(Problem,base,a,b,{1,F,1,20});
    child = Problem.Evaluation(Dec);
end