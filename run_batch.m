%RUN_BATCH Compare Cartesian/MEE coordinates and Tanh/L2-norm smoothing.
% The default experiment uses 100 seeded attempts for each of the four cases.
% Results are saved below Results/Batch; existing results are analyzed on rerun.

clc; clear; close all;

projectFolder = fileparts(mfilename("fullpath"));
addpath(fullfile(projectFolder, "Generated"));
addpath(fullfile(projectFolder, "Frame Convertions"));
addpath(fullfile(projectFolder, "Plotting"));
addpath(fullfile(projectFolder, "Symbolic"));

generatedFolder = fullfile(projectFolder, "Generated"); % Symbolic outputs

mu_sun = 1.32712440018e11;

model.mu = 1; % Nondimensional gravitational parameter
model.DU = 1.495978707 * 1e8; % km
model.TU = sqrt(model.DU^3/mu_sun); % s

model.VU = model.DU/model.TU; % km/s
model.MU = 4000; % kg (initial wet mass)
model.FU = model.MU * (model.DU*1e3)/(model.TU^2); % N (kg*m/s^2)

BC.m0 = 4000/model.MU; % kg into ND
params.Isp = 3000 /model.TU; % s into ND
params.g0 = 9.80665*1e-3 /(model.DU/model.TU^2); % km/s^2 into ND
params.c = params.Isp*params.g0; % ND
params.T_max = 0.32 /model.FU; % N(kg*m/s^2) into ND
BC.TOF = 3534 *24*60*60/model.TU; % days into ND
N_rev = 5; % Additional full revolutions in the MEE terminal longitude

r_E = [-3637871.081; 147099798.784; -2261.441]/model.DU; % ND
v_E = [-30.265097; -0.8486854; 0.505 *1e-4]/model.VU; % ND
BC.X0 = [r_E; v_E];

r_D = [-302452014.884; 316097179.632; 82872290.0755]/model.DU; % ND
v_D = [-4.533473; -13.110309; 0.656163]/model.VU; % ND
BC.Xf = [r_D; v_D];
BCcart = BC;

cases = {
    "cartesian", "tanh"
    "cartesian", "L2-norm"
    "mee",       "tanh"
    "mee",       "L2-norm"
    };

cartesianBackend = "mex"; % Choose symbolic or mex for Cartesian F and A_STM.


rhoValues = 10.^-(0:5);
shootingTol = 1e-6;
maxStage1Trials = 10;
NoOfAttempts = 100;

% Bound the propagation time for each initial costate trial.
maxGuessSeconds = 60; % Seconds per initial-guess trial

% Results Folder
batchFolder = fullfile(projectFolder, "Results", "Batch");
if ~isfolder(batchFolder)
    mkdir(batchFolder);
end

batchFile = fullfile(batchFolder, "batchResults.mat");

if ~isfile(batchFile)

    numberOfCases = size(cases,1);
    seeds = reshape(1:(numberOfCases*NoOfAttempts), ...
        NoOfAttempts, numberOfCases).';
    runs = cell(numberOfCases,NoOfAttempts); % Start a fresh batch
    save(batchFile, "runs", "seeds", "rhoValues", "BCcart", "model");

    for caseIndex = 1:size(cases,1)
        coordinates = cases{caseIndex,1};
        method = cases{caseIndex,2};

        BC = BCcart;

        if coordinates == "cartesian"
            if method == "tanh"
                dynamics = @cartesianTanhDynamics;
                alpha = @cartesianTanhDirection;
                hamiltonian = @cartesianTanhHamiltonian;
                A_STM = @cartesianTanhSTM;
                switching = @cartesianTanhSwitching;
            else
                dynamics = @cartesianL2Dynamics;
                alpha = @cartesianL2Direction;
                hamiltonian = @cartesianL2Hamiltonian;
                A_STM = @cartesianL2STM;
                switching = @cartesianL2Switching;
            end

            % Capability to switch to mex ode propagation for F and STM
            if cartesianBackend == "mex"
                if method == "tanh"
                    dynamics = @(t,z,par) full(cartesianTanhCasadiC('cartesianTanhDynamics',t,z,par));
                    A_STM = @(t,z,par) full(cartesianTanhCasadiC('cartesianTanhSTM',t,z,par));
                else
                    dynamics = @(t,z,par) full(cartesianL2CasadiC('cartesianL2Dynamics',t,z,par));
                    A_STM = @(t,z,par) full(cartesianL2CasadiC('cartesianL2STM',t,z,par));
                end
            elseif cartesianBackend ~= "symbolic"
                error('cartesianBackend must be "symbolic" or "mex".');
            end

        else

            % Convert Boundary Conditions from Cartesian to MEE
            BC.X0 = cartesian2mee(BC.X0, model.mu);
            BC.Xf = cartesian2mee(BC.Xf, model.mu);

            % Always make true longitude L is larger than initial state
            if BC.Xf(6)-BC.X0(6) < 0
                BC.Xf(6) = BC.Xf(6)+2*pi;
            end

            BC.Xf(6) = BC.Xf(6) + N_rev*2*pi; % Controlled N_rev trajectory

            if method == "tanh"
                alpha = @meeTanhDirection;
                hamiltonian = @meeTanhHamiltonian;
                switching = @meeTanhSwitching;
                dynamics = @(t,z,par) full(meeTanhCasadiC('meeTanhDynamics',t,z,par));
                A_STM    = @(t,z,par) full(meeTanhCasadiC('meeTanhSTM',t,z,par));

            else
                alpha = @meeL2Direction;
                hamiltonian = @meeL2Hamiltonian;
                switching = @meeL2Switching;
                dynamics = @(t,z,par) full(meeL2CasadiC('meeL2Dynamics',t,z,par));
                A_STM    = @(t,z,par) full(meeL2CasadiC('meeL2STM',t,z,par));
            end
        end

        options = optimoptions("fsolve", "Algorithm","trust-region-dogleg", ...
            "SpecifyObjectiveGradient",true, "Display","off", "MaxFunctionEvaluations",3000);

        odeOptions = odeset("RelTol",1e-13,"AbsTol",1e-13);

        for attempt = 1:NoOfAttempts

            seedValue = seeds(caseIndex,attempt);
            rng(seedValue,"twister"); % Random value in sequence

            % Initialize run struct before each solve
            run.coordinates = coordinates;
            run.method = method;
            run.attempt = attempt;
            run.seed = seedValue;
            run.lambda0 = NaN(7,1);  % Filled with the accepted rho = 1 guess.
            run.stage1Trials = 0;
            run.stage1Accepted = false;
            run.lastRho = NaN;
            run.lambdaSolved = NaN(7,1);
            run.finalMassND = NaN;
            run.residualNorm = NaN;
            run.residualInf = NaN;
            run.failedRho = NaN;
            run.completedAll = false;
            run.failureReason = "";

            fprintf("Running %s coordinates, %s smoothing, attempt %d / %d\n", ...
                coordinates, method, attempt, NoOfAttempts);

            % Continue root-finding until a costate values if found
            % satisfying rho = 1

            params.rho = rhoValues(1);
            paramVector = [model.mu, params.T_max, params.c, params.rho];
            rootFunction = @(lambda) shootingRoot(lambda, dynamics, A_STM, BC, paramVector, odeOptions);
            lastStage1Failure = "";

            % Find rho = 1 costate
            for trial = 1:maxStage1Trials
                run.stage1Trials = trial;

                % Costate Initial guess
                candidateLambda0 = rand(7,1);
                if coordinates == "mee"
                    candidateLambda0(1:6) = 0.1*candidateLambda0(1:6);
                end

                %
                guessClock = tic;
                timedDynamics = @(t,z,par) timedEval(t,z,par,dynamics,guessClock,maxGuessSeconds);
                timedSTM = @(t,z,par) timedEval(t,z,par,A_STM,guessClock,maxGuessSeconds);

                trialRoot = @(lambda) shootingRoot( lambda,timedDynamics, ...
                    timedSTM,BC,paramVector,odeOptions);

                try
                    % Root-finding for this candidate at rho = 1.
                    [candidateSolved,candidateR,rootExitflag] = fsolve(trialRoot,candidateLambda0,options);
                catch ME % Root-finding failure if exceeds time
                    if strcmp(ME.identifier,'Shooting:GuessTimeout')
                        lastStage1Failure = sprintf('Trial %d exceeded 60 seconds',trial);
                        continue                 % Next random guess, same batch attempt
                    end
                    rethrow(ME)
                end

                if toc(guessClock) >= maxGuessSeconds
                    lastStage1Failure = sprintf('Trial %d exceeded 60 seconds',trial);
                    continue
                end

                residual = norm(candidateR);
                if isfinite(residual) && residual <= shootingTol && all(isfinite(candidateSolved))
                    run.stage1Accepted = true;
                    run.lambda0 = candidateLambda0;
                    run.lastRho = params.rho;
                    run.lambdaSolved = candidateSolved;
                    run.residualNorm = residual;
                    run.residualInf = norm(candidateR,inf);
                    lambda_input = candidateSolved;
                    fprintf("rho = 1 solved after %d random guesses (seed %d).\n", ...
                        trial, seedValue);
                    break
                end

                lastStage1Failure = sprintf('fsolve exitflag %d; terminal residual %.3e', ...
                    rootExitflag, residual);
            end

            if ~run.stage1Accepted
                run.failedRho = rhoValues(1);
                run.failureReason = sprintf( 'rho = 1 failed after %d guesses. Last result: %s', ...
                    maxStage1Trials, lastStage1Failure);
            else

                % The accepted rho = 1 solution seeds every later stage.
                for k = 2:numel(rhoValues)

                    % Update rho in paramVector
                    params.rho = rhoValues(k);
                    paramVector = [model.mu, params.T_max, params.c, params.rho];
                    rootFunction = @(lambda) shootingRoot( lambda, dynamics, A_STM, ...
                    BC, paramVector, odeOptions);

                    % Numerical continuation root-finding
                    [lambdaSolved, Rroot, rootExitflag] = fsolve(rootFunction, ...
                    lambda_input, options);

                    residual= norm(Rroot);

                    % Failure in root-finding continuation
                    if ~isfinite(residual) || residual > shootingTol || ...
                            any(~isfinite(lambdaSolved))
                        run.failedRho = params.rho;
                        run.failureReason = sprintf( 'fsolve exitflag %d; terminal residual %.3e', ...
                            rootExitflag, residual);
                        break
                    end

                    lambda_input = lambdaSolved;
                    run.lastRho = params.rho;
                    run.lambdaSolved = lambdaSolved;
                    run.residualNorm = residual;
                    run.residualInf = norm(Rroot,inf);
                end

            end

            if ~isnan(run.lastRho) % In case any rho = 1 case fails

                parLast = [model.mu, params.T_max, params.c, run.lastRho];
                z0 = [BC.X0; BC.m0; run.lambdaSolved];
                [~, zHistory] = ode113(@(t,z) dynamics(t,z,parLast), [0,BC.TOF], z0, odeOptions);

                run.finalMassND = zHistory(end,7);
            end

            run.completedAll = (run.lastRho == rhoValues(end)) && isfinite(run.finalMassND);

            runs{caseIndex,attempt} = run;
            save(batchFile, "runs", "seeds", "rhoValues", "BCcart", "model");
        end

        savedMask = ~cellfun(@isempty,runs(caseIndex,:));
        caseRuns = [runs{caseIndex,savedMask}];

        if ~isempty(caseRuns)
            accepted = nnz([caseRuns.stage1Accepted]);
            completed = nnz([caseRuns.completedAll]);
            fprintf("%s / %s: rho=1 accepted %d/%d, continuation completed %d/%d accepted \n", ...
                coordinates, method, accepted, numel(caseRuns), completed, accepted);
        end
    end
end

% Analyze batch test results
Results = load(batchFile, "runs", "seeds", "rhoValues", "BCcart", "model");
names = ["Cartesian Tanh"; "Cartesian L2-Norm"; "MEE Tanh"; "MEE L2-Norm"];
completed = zeros(4,1);
bestKg = nan(4,1);
medianKg = nan(4,1);
allKg = [];
groups = [];

for c = 1:4
    Runs = [Results.runs{c,:}]; % 100 run structs
    good = [Runs.completedAll];
    kg = [Runs.finalMassND] * Results.model.MU;
    kg = kg(good & isfinite(kg));

    completed(c) = nnz(good);
    if ~isempty(kg)
        bestKg(c) = max(kg);
        medianKg(c) = median(kg);
    end
    allKg = [allKg; kg(:)];
    groups = [groups; repmat(c,numel(kg),1)];
end

summary = table(names,completed,100*completed/100,bestKg,medianKg, ...
    'VariableNames',{'Case','Completed','CompletionPct','BestMassKg','MedianMassKg'})

figure
boxchart(groups,allKg);
xticks(1:4);
xticklabels(names);
ylabel('Final mass (kg)'); grid on;


% Plot the MEE tanh and L2 results.
meeX0 = cartesian2mee(BCcart.X0,model.mu);
t = linspace(0,BCcart.TOF,800);
methods = ["tanh","L2-norm"];
dynamicsMEE = {
    @(time,z,p) full(meeTanhCasadiC('meeTanhDynamics',time,z,p))
    @(time,z,p) full(meeL2CasadiC('meeL2Dynamics',time,z,p))
    };
throttle = zeros(2,numel(t));

for i = 1:2
    run = Results.runs{2+i,1};
    p = [model.mu,params.T_max,params.c,run.lastRho];
    z0 = [meeX0;BCcart.m0;run.lambdaSolved];
    sol = ode113(@(time,z) dynamicsMEE{i}(time,z,p), ...
        [0 BCcart.TOF],z0,odeset("RelTol",1e-13,"AbsTol",1e-13));
    Z = deval(sol,t);
    switchFun = @meeTanhSwitching;
    if i == 2
        switchFun = @meeL2Switching;
    end
    S = arrayfun(@(j) switchFun(Z(:,j),p),1:numel(t));
    throttle(i,:) = arrayfun(@(s) smoothThrottle(s,run.lastRho,methods(i)),S);
    if i == 1
        switchingHistory = S;
    end
end

figure("Name","First MEE results");
plot(t,throttle(1,:),"-","LineWidth",1.5,"DisplayName","tanh"); hold on;
plot(t,throttle(2,:),":","LineWidth",1.8,"DisplayName","L2");
plot(t,switchingHistory,"-","LineWidth",1.3, ...
    "DisplayName","switching function");
yline(0,"k--","HandleVisibility","off");
xlabel("Time from departure (TU)");
ylabel("Throttle \delta and switching function S");
grid on; legend("Location","bestoutside");

%% Local Functions

function [R, gradR] = shootingRoot( lambda0, dynamics, A_STM, BC, paramVector, odeOptions)
% Root finder function. Outputs Residual and gradient
    [~, yHistory] = propagate(dynamics, A_STM, lambda0, BC, paramVector, odeOptions);

    yf = yHistory(end,:).';
    zf = yf(1:14);
    PhiFinal = reshape(yf(15:end),14,14);

    [R, gradR] = SingleShooting_ResidualAndJacobian(zf, PhiFinal, BC);
end


function [R, gradR] = SingleShooting_ResidualAndJacobian(zf, STMf, BC)
% Propagate the initial state and form the terminal boundary residual.
% The shooting unknowns are the seven initial costate values.

    terminalError = zf(1:6) - BC.Xf(1:6);
    R = [terminalError; zf(14)];

    C = zeros(7,14);
    C(1:6,1:6) = eye(6); C(end,end) = 1;
    D = zeros(14,7);
    D(8:end,:) = eye(7);

    gradR = C*STMf*D;
end


function ydot = AugmentedDynamics(t, y, dynamics, A_STM, paramVector)
% Calculates zdot and the full state transition matrix.
    z = y(1:14);
    Phi = reshape(y(15:end),14,14);

    zdot = dynamics(t, z, paramVector);
    A = A_STM(t, z, paramVector);
    Phidot = A * Phi;

    ydot = [zdot; Phidot(:)]; % 14 states + 14*14 STM entries = 210 rows
end

function [tHistory, yHistory] = propagate(dynamics, A_STM, lambda0, BC, paramVector, odeOptions)
% Propagate the augmented system to the terminal time.

    z0 = [BC.X0; BC.m0; lambda0];
    Phi0 = eye(14);
    Phi0 = Phi0(:); % Collapse into a column vector

    y0 = [z0; Phi0]; % 14 + 14*14 = 210 rows

    % Dynamics and STM propagation
    [tHistory, yHistory] = ode113(@(t,y) AugmentedDynamics(t, y, dynamics, A_STM, paramVector), ...
        [0, BC.TOF], y0, odeOptions);

end


function value = timedEval(t,z,par,fun,clock,limitSeconds)
    if toc(clock) >= limitSeconds
        error('Shooting:GuessTimeout', ...
            'Initial guess exceeded %.0f seconds.',limitSeconds);
    end
    value = fun(t,z,par);
end
