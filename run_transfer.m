%RUN_TRANSFER Solve one Earth-to-Dionysus transfer with smoothing continuation.
% Edit the configuration below to select the formulation and boundary values.
% Generated functions must be available before running this script.

clc; clear;close all;

projectFolder = fileparts(mfilename("fullpath"));
addpath(fullfile(projectFolder, "Generated"));
addpath(fullfile(projectFolder, "Frame Convertions"));
addpath(fullfile(projectFolder, "Plotting"));
addpath(fullfile(projectFolder, "Symbolic"));

generatedFolder = fullfile(projectFolder, "Generated"); % Symbolic outputs

method = "tanh"; % Choose method: tanh or L2-norm
coordinates = "mee"; % Choose coordinates: cartesian or mee
cartesianBackend = "mex"; % Choose symbolic or mex for Cartesian F and A_STM.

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
BCcart = BC; % Keep Cartesian boundary states for visualization.

if coordinates == "cartesian"
    if method == "tanh"
        dynamics = @cartesianTanhDynamics;
        alpha = @cartesianTanhDirection;
        hamiltonianFcn = @cartesianTanhHamiltonian;
        A_STM = @cartesianTanhSTM;
        switching = @cartesianTanhSwitching;
    else
        dynamics = @cartesianL2Dynamics;
        alpha = @cartesianL2Direction;
        hamiltonianFcn = @cartesianL2Hamiltonian;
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

    % Unwrap the terminal longitude before adding the requested revolutions.
    if BC.Xf(6)-BC.X0(6) < 0
        BC.Xf(6) = BC.Xf(6)+2*pi;
    end

    BC.Xf(6) = BC.Xf(6) + N_rev*2*pi; % Controlled N_rev trajectory

    if method == "tanh"
        alpha = @meeTanhDirection;
        hamiltonianFcn = @meeTanhHamiltonian;
        switching = @meeTanhSwitching;
        dynamics = @(t,z,par) full(meeTanhCasadiC('meeTanhDynamics',t,z,par));
        A_STM    = @(t,z,par) full(meeTanhCasadiC('meeTanhSTM',t,z,par));

    else
        alpha = @meeL2Direction;
        hamiltonianFcn = @meeL2Hamiltonian;
        switching = @meeL2Switching;
        dynamics = @(t,z,par) full(meeL2CasadiC('meeL2Dynamics',t,z,par));
        A_STM    = @(t,z,par) full(meeL2CasadiC('meeL2STM',t,z,par));
    end
end
assert(isa(hamiltonianFcn,"function_handle"), ...
    "Hamiltonian evaluator must be a function handle.");

options = optimoptions("fsolve", "Algorithm","trust-region-dogleg", ...
    "SpecifyObjectiveGradient",true, "Display","iter", "MaxFunctionEvaluations",3000);

odeOptions = odeset("RelTol",1e-13,"AbsTol",1e-13);

% Six rho stages. Retry random guesses only at rho = 1.
rhoValues = 10.^-(0:5);
shootingTol = 1e-6;
maxStage1Trials = 10;

params.rho = rhoValues(1);
paramVector = [model.mu, params.T_max, params.c, params.rho];

% Root-finder function
rootFunction = @(lambda) shootingRoot(lambda, dynamics, A_STM, BC, ...
    paramVector, odeOptions);

stage1Solved = false;
lastStage1Failure = "";


for stage1Trials = 1:maxStage1Trials

    % Progress display
    if mod(stage1Trials,5) == 1
        fprintf("rho = 1: Guess number %d \n", stage1Trials);
    end

    % Initial costate guess generation with costate updates until
    % convergence for rho = 1
    candidateLambda0 = rand(7,1); % From [0,1]
    if coordinates == "mee"
        candidateLambda0(1:6) = 0.1*candidateLambda0(1:6);
    end


    % Root-finding for initial guess
    [candidateSolved, candidateR, rootExitflag] = fsolve(rootFunction, candidateLambda0, options);

    residual = norm(candidateR);

    if isfinite(residual) && residual <= shootingTol && all(isfinite(candidateSolved))
        stage1Solved = true;
        lambda0 = candidateLambda0;
        lambdaSolved = candidateSolved;
        Rroot = candidateR;

        fprintf("rho = 1 solved after %d random guesses.\n", stage1Trials);
        break
    end

    lastStage1Failure = sprintf( "fsolve exitflag %d; terminal residual %.3e", ...
        rootExitflag, residual);
end


if stage1Solved == false
    error("rho = 1 did not converge after %d guesses.", maxStage1Trials);
end


% Numerical continuation on lambda for smaller rho values
lambda_input = lambdaSolved;

for k = 1:numel(rhoValues)
    % Update rho in paramVector
    params.rho = rhoValues(k);
    paramVector = [model.mu, params.T_max, params.c, params.rho];

    rootFunction = @(lambda) shootingRoot(lambda, dynamics, A_STM, BC, ...
        paramVector, odeOptions);

    if k > 1 % No need to solve for k = 1 (rho = 1 scenario)
        [lambdaSolved, Rroot, rootExitflag] = fsolve(rootFunction, lambda_input, options);
    end

    residual = norm(Rroot);

    if ~isfinite(residual) || residual > shootingTol || any(~isfinite(lambdaSolved))
        error("Continuation stopped at rho = %.5g: terminal residual %.3e, exitflag %d.", ...
            params.rho, residual, rootExitflag);
    end

    % Propagate dynamics and s and delta
    [timeTU, yHistory] = propagate(dynamics, A_STM, lambdaSolved, BC, paramVector, odeOptions);
    Z = yHistory(:,1:14).';
    S = arrayfun(@(idx) switching(Z(:,idx), paramVector), 1:numel(timeTU));
    delta = arrayfun(@(s) smoothThrottle(s, params.rho, method), S);
    assert(size(Z,2) == numel(timeTU), ...
        "State history and time history have different lengths.");
    hamiltonianHistory = arrayfun( ...
        @(idx) hamiltonianFcn(Z(:,idx), paramVector), 1:size(Z,2));

    results(k).rho = params.rho;
    results(k).timeTU = timeTU;
    results(k).switchingFunction = S(:);
    results(k).delta = delta(:);
    results(k).hamiltonian = hamiltonianHistory(:);
    results(k).cost = BC.m0 - Z(7,end);
    results(k).finalMass = Z(7,end);
    results(k).lambda = lambdaSolved;
    results(k).terminalResidual = Rroot;
    fprintf("rho = %.5g, cost = %.9g, residual 2-norm = %.3e, max component = %.3e\n", ...
        params.rho, results(k).cost, residual, norm(Rroot,inf));

    lambda_input = lambdaSolved;
end

% Plotting
plotContinuationControls(results, method, model.MU);
if coordinates == "cartesian"
    plotCartesianTransfer(dynamics, alpha, lambdaSolved, BC, ...
        paramVector, odeOptions, method);
else
    plotMEETransfer(dynamics, alpha, switching, lambdaSolved, ...
        BC, BCcart, paramVector, odeOptions, method);
end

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
