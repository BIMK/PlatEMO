function Population = SearchOneGeneration_D(Problem,Population,B,actionID,history,gensSinceChange)
% Generate and insert one offspring at a time, then reinsert the elitists

%------------------------------- Copyright --------------------------------
% Copyright (c) 2026 BIMK Group. You are free to use the PlatEMO for
% research purposes. All publications which use this platform or any code
% in the platform should acknowledge the use of "PlatEMO" and reference "Ye
% Tian, Ran Cheng, Xingyi Zhang, and Yaochu Jin, PlatEMO: A MATLAB platform
% for evolutionary multi-objective optimization [educational forum], IEEE
% Computational Intelligence Magazine, 2017, 12(4): 73-87".
%--------------------------------------------------------------------------

    N = length(Population);
    if N == 1
        return;  % No mating pair is available
    end

    % Initialize the nondominated archive
    [Population, Fitness] = DynamicSelection(Population, N);
    Archive  = Population(Fitness < 1);
    Elitists = Population;

    for i = 1 : N
        Offspring = GenerateOffspring(Problem, Population, Archive, Fitness, B, i, actionID, history, gensSinceChange);
        [Population,Fitness] = DynamicSelection([Population, Offspring], N);
        Archive   = Population(Fitness < 1);
    end

    % Reinsert the previous generation
    Population = DynamicSelection([Population, Elitists], N);
end

function Offspring = GenerateOffspring(Problem, Population, Archive, Fitness, B, i, actionID, history, gensSinceChange)
    N     = length(Population);
    decay = 1-0.15*min(gensSinceChange/10,1);

    switch actionID
        case 1
            % Neighborhood GA
            localPool = unique([i, B(i,:)]);
            localFit  = Fitness(localPool);
            if rand < 0.75
                [~, sortedIdx] = sort(localFit, 'ascend');
                keepTop        = max(2, ceil(0.6 * numel(localPool)));
                localPool      = localPool(sortedIdx(1:keepTop));
                localFit       = Fitness(localPool);
            end

            p1 = localPool(TournamentSelection(2,1,localFit));
            p2 = localPool(TournamentSelection(2,1,localFit));
            while p2 == p1
                p2 = localPool(TournamentSelection(2,1,localFit));
            end
            Offspring = OperatorGAhalf(Problem, [Population(p1), Population(p2)]);

        case 2
            % Archive-assisted GA
            p1 = TournamentSelection(2,1,Fitness);
            a1 = randi(numel(Archive));
            Offspring = OperatorGAhalf(Problem, [Population(p1), Archive(a1)]);

        case 3
            % Population-based DE
            idx = randperm(N, min(3, N));
            while numel(idx) < 3
                idx = [idx, randi(N)]; %#ok<AGROW>
            end
            x1 = Population(idx(1)).dec;
            x2 = Population(idx(2)).dec;
            x3 = Population(idx(3)).dec;

            F         = 0.70*decay + 0.08 * min(gensSinceChange / 5, 1);
            CR        = 0.60;
            dec       = localDERandOne(x1, x2, x3, Problem.lower, Problem.upper, F, CR);
            dec       = localPolynomialMutation(dec, Problem.lower, Problem.upper, 12);
            Offspring = Problem.Evaluation(dec);

        case 4
            % History-guided DE
            target = Population(TournamentSelection(2,1,Fitness)).dec;
            r      = randperm(N,2);
            r1     = Population(r(1)).dec;
            r2     = Population(r(2)).dec;

            guide = Archive(randi(numel(Archive))).dec;
            if history.count >= 2
                drift = history.decCenters{history.count} - history.decCenters{history.count - 1};
            else
                drift = zeros(1, numel(target));
            end
            driftWeight = min(gensSinceChange / 6, 1);
            guide       = guide + 0.45 * driftWeight * drift;

            dec       = localGuidedDE(target, r1, r2, guide, Problem.lower, Problem.upper, 0.45*decay, 0.80);
            dec       = localPolynomialMutation(dec, Problem.lower, Problem.upper, 18);
            Offspring = Problem.Evaluation(dec);
    end
end

function child = localDERandOne(r1, r2, r3, lower, upper, F, CR)
    D           = numel(r1);
    v           = r1 + F * (r2 - r3);
    child       = r1;
    jrand       = randi(D);
    mask        = rand(1, D) < CR;
    mask(jrand) = true;
    child(mask) = v(mask);
    child       = min(max(child,lower),upper);
end

function child = localGuidedDE(x, r1, r2, guide, lower, upper, F, CR)
    D           = numel(x);
    v           = x + 0.30 * (guide - x) + F * (r1 - r2);
    child       = x;
    jrand       = randi(D);
    mask        = rand(1, D) < CR;
    mask(jrand) = true;
    child(mask) = v(mask);
    child       = min(max(child,lower),upper);
end

function y = localPolynomialMutation(x, lower, upper, etaM)
    D    = numel(x);
    proM = 1 / D;
    y    = x;

    for j = 1 : D
        if rand < proM
            delta1 = (y(j) - lower(j)) / (upper(j) - lower(j) + 1e-12);
            delta2 = (upper(j) - y(j)) / (upper(j) - lower(j) + 1e-12);
            rnd    = rand;
            mutPow = 1 / (etaM + 1);

            if rnd <= 0.5
                xy     = 1 - delta1;
                val    = 2 * rnd + (1 - 2 * rnd) * (xy^(etaM + 1));
                deltaq = val^mutPow - 1;
            else
                xy     = 1 - delta2;
                val    = 2 * (1 - rnd) + 2 * (rnd - 0.5) * (xy^(etaM + 1));
                deltaq = 1 - val^mutPow;
            end

            y(j) = y(j) + deltaq * (upper(j) - lower(j));
        end
    end

    y = min(max(y,lower),upper);
end