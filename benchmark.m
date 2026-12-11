%BENCHMARK Compare the four code versions for each coordinate and smoothing case.
%   Each version propagates the dynamics and STM over 10 TU using the same
%   initial conditions and ODE tolerances.The finite-difference version
%   uses Matlab dynamics to calculate A.

projectFolder = fileparts(mfilename('fullpath'));
generatedFolder = fullfile(projectFolder,'Generated');
addpath(generatedFolder);
addpath(fullfile(projectFolder,'Frame Convertions'));


if exist('casadi.MX', 'class') ~= 8
    error(['CasADi is required for this benchmark. Install a version ', ...
        'compatible with your MATLAB release and configure its MATLAB ', ...
        'interface on the current MATLAB path.']);
end

% Nondimensional Earth departure states
muSun = 1.32712440018e11; % km^3/s^2
DU = 1.495978707e8; % km = 1 AU
TU = sqrt(DU^3/muSun); % s
VU = DU/TU; % km/s
MU = 4000; % kg
FU = MU*(DU*1e3)/TU^2; % N
Tmax = 0.32/FU;
c = (3000/TU)*(9.80665e-3/(DU/TU^2));
par = [1,Tmax,c,1]; % [mu,T_max,c,rho]

xEarth = [[-3637871.081;147099798.784;-2261.441]/DU; [-30.265097;-0.8486854;0.505e-4]/VU];
lambdaCartesian = [0.10;-0.05;0.03;0.04;-0.02;0.06;0.20];
zCartesian = [xEarth;1;lambdaCartesian];
meeEarth = cartesian2mee(xEarth,1);

% Transform the Cartesian costates so both cases start from the same trajectory.
JcartMEE = meeToCartesianJacobian(meeEarth,1);
lambdaMEE = [JcartMEE.'*lambdaCartesian(1:6);lambdaCartesian(7)];
zMEE = [meeEarth;1;lambdaMEE];

tspan = [0,10];                     % TU
odeOptions = odeset('RelTol',1e-9,'AbsTol',1e-11);
fdStep = eps^(1/3);                % Central difference step scale
repeats = 3;                       % Report median wall time

% Run both smoothing methods in Cartesian and MEE coordinates.
cases = {
    'cartesian','tanh',    'cartesianTanh'
    'cartesian','L2-norm', 'cartesianL2'
    'mee',      'tanh',    'meeTanh'
    'mee',      'L2-norm', 'meeL2'
};
implementationNames = ["Symbolic MATLAB","CasADi","C MEX", ...
                       "Finite difference"];
nRows = size(cases,1)*numel(implementationNames);

Coordinates = strings(nRows,1);
Smoothing = strings(nRows,1);
Implementation = strings(nRows,1);
Seconds = zeros(nRows,1);
Speedup = zeros(nRows,1);
Steps = zeros(nRows,1);
FError = zeros(nRows,1);
AError = zeros(nRows,1);
FinalStateError = zeros(nRows,1);
FinalSTMError = zeros(nRows,1);

for caseIndex = 1:size(cases,1)
    coordinates = cases{caseIndex,1};
    smoothing = cases{caseIndex,2};
    prefix = cases{caseIndex,3};
    if strcmp(coordinates,'cartesian')
        z0 = zCartesian;
    else
        z0 = zMEE;
    end
    Phi0 = eye(14);
    y0 = [z0;Phi0(:)];

    % Load the generated functions for this case.
    dynamicsName = [prefix 'Dynamics'];
    stmName = [prefix 'STM'];
    mexName = [prefix 'CasadiC'];
    dynamicsFile = fullfile(generatedFolder, ...
        [prefix 'CasadiDynamics.casadi']);
    stmFile = fullfile(generatedFolder,[prefix 'CasadiSTM.casadi']);
    mexFile = fullfile(generatedFolder,[mexName '.' mexext]);
    if ~isfile(dynamicsFile) || ~isfile(stmFile) || ~isfile(mexFile)
        error('Missing CasADi or MEX output for %s. Build it first.',prefix);
    end

    symbolicF = str2func(dynamicsName);
    symbolicA = str2func(stmName);
    casadiF = casadi.Function.load(char(dynamicsFile));
    casadiA = casadi.Function.load(char(stmFile));
    mexFunction = str2func(mexName);

    Fsymbolic = @(t,z) symbolicF(t,z,par);
    Asymbolic = @(t,z) symbolicA(t,z,par);
    Fcasadi = @(t,z) full(casadiF(t,z,par));
    Acasadi = @(t,z) full(casadiA(t,z,par));
    Fmex = @(t,z) full(mexFunction(dynamicsName,t,z,par));
    Amex = @(t,z) full(mexFunction(stmName,t,z,par));
    Afd = @(t,z) finiteDifferenceA(Fsymbolic,t,z,fdStep);

    % The finite-difference case uses symbolic.
    F = {Fsymbolic,Fcasadi,Fmex,Fsymbolic};
    A = {Asymbolic,Acasadi,Amex,Afd};
    % Use symbolic MATLAB as the reference for the agreement checks.
    referenceF = Fsymbolic(0,z0);
    referenceA = Asymbolic(0,z0);
    referenceFinal = [];

    fprintf('\n%s / %s: 10 TU, full 14-by-14 STM\n', ...
        coordinates,smoothing);
    for implementationIndex = 1:numel(implementationNames)
        row = (caseIndex-1)*numel(implementationNames) + implementationIndex;
        Coordinates(row) = string(coordinates);
        Smoothing(row) = string(smoothing);
        Implementation(row) = implementationNames(implementationIndex);

        Fhere = F{implementationIndex};
        Ahere = A{implementationIndex};
        f0 = Fhere(0,z0);
        a0 = Ahere(0,z0);
        assert(isequal(size(f0),[14,1]) && ...
               isequal(size(a0),[14,14]), ...
               'Wrong F or A size for %s / %s.', ...
               prefix,implementationNames(implementationIndex));
        FError(row) = scaledError(f0,referenceF);
        AError(row) = scaledError(a0,referenceA);

        % Time the complete propagation, including the STM.
        rhs = @(t,y) augmentedRhs(t,y,Fhere,Ahere);
        rhs(0,y0);               % Warm up outside the timed runs.
        times = zeros(repeats,1);
        for repeat = 1:repeats
            tic
            [tHistory,yHistory] = ode113(rhs,tspan,y0,odeOptions);
            times(repeat) = toc;
        end
        Seconds(row) = median(times);
        Steps(row) = numel(tHistory)-1;
        final = yHistory(end,:).';
        assert(all(isfinite(final)), ...
            'Nonfinite propagation for %s / %s.', ...
            prefix,implementationNames(implementationIndex));

        if implementationIndex == 1
            referenceFinal = final;
        end
        FinalStateError(row) = scaledError(final(1:14), ...
            referenceFinal(1:14));
        FinalSTMError(row) = scaledError( ...
            reshape(final(15:end),14,14), ...
            reshape(referenceFinal(15:end),14,14));
        fprintf('  %-18s %.4g s, %d steps\n', ...
            implementationNames(implementationIndex), ...
            Seconds(row),Steps(row));
    end

    rows = (caseIndex-1)*numel(implementationNames) + ...
           (1:numel(implementationNames));
    % Report speedup relative to symbolic MATLAB for the same case.
    Speedup(rows) = Seconds(rows(1))./Seconds(rows);
end

results = table(Coordinates,Smoothing,Implementation,Seconds, ...
    Speedup,Steps,FError,AError,FinalStateError,FinalSTMError);
fprintf('\n10 TU propagation timing, rho = %.3g (median of %d runs)\n', ...
    par(4),repeats);
disp(results(:,{'Coordinates','Smoothing','Implementation', ...
                'Seconds','Speedup','Steps'}))
fprintf('\nNumerical agreement versus symbolic MATLAB\n');
disp(results(:,{'Coordinates','Smoothing','Implementation', ...
                'FError','AError','FinalStateError','FinalSTMError'}))


function ydot = augmentedRhs(t,y,F,A)
    z = y(1:14);
    Phi = reshape(y(15:end),14,14);
    zdot = F(t,z);
    Phidot = A(t,z)*Phi;
    ydot = [zdot;Phidot(:)];
end

function A = finiteDifferenceA(F,t,z,stepScale)
    % Perturb one variable at a time to form the columns of A.
    A = zeros(14,14);
    for j = 1:14
        h = stepScale*max(1,abs(z(j)));
        offset = zeros(14,1);
        offset(j) = h;
        A(:,j) = (F(t,z+offset)-F(t,z-offset))/(2*h);
    end
end

function J = meeToCartesianJacobian(mee,mu)
    J = zeros(6,6);
    for j = 1:6
        h = 1e-6;
        offset = zeros(6,1);
        offset(j) = h;
        J(:,j) = (mee2cartesian(mee+offset,mu) - mee2cartesian(mee-offset,mu))/(2*h);
    end
end

function value = scaledError(actual,reference)
    value = norm(actual(:)-reference(:))/max(1,norm(reference(:)));
end
