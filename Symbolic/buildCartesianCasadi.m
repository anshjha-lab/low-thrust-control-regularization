function buildCartesianCasadi(method, prefix)

    import casadi.*

    t = SX.sym('t');
    y = SX.sym('y',14); % [x y z vx vy vz m lambda(1:7)]
    par = SX.sym('par',4); % [mu T_max c rho]

    X = y(1:6);
    m = y(7);
    X_a =[X;m];

    P = y(8:13);
    Pm = y(14);
    mu = par(1);
    T_max = par(2);
    c = par(3);
    rho = par(4);

    % Dynamics
    r_vec = X(1:3);
    v_vec = X(4:6);
    r = norm(r_vec);
    alpha = SX.sym('alpha',3);
    delta = SX.sym('delta');

    A = [v_vec; -mu/r^3*r_vec];
    B = zeros(6,3);
    B(4:6,:) = eye(3);

    Xdot = A + (T_max/m)*delta*B*alpha;
    mdot = -(T_max/c)*delta;
    stateDot = [Xdot; mdot];

    % Hamiltonian
    Hraw = (T_max/c)*delta + P.'*Xdot + Pm*mdot;

    % Differentiate while the controls are independent.
    costateDot = -jacobian(Hraw,X_a).';
    Fraw = [stateDot; costateDot];

    uop = -B.'*P/norm(B.'*P);
    S = c*norm(B.'*P)/m + Pm - 1;

    [deltaSmooth,~] = smoothThrottle(S, rho, method);

    controls = [alpha; delta];
    optimalControls = [uop; deltaSmooth];
    F = substitute(Fraw,controls,optimalControls);
    Hop = substitute(Hraw,controls,optimalControls);

    A_STM = jacobian(F,y);

    if method == "tanh"
        tag = 'Tanh';
    else
        tag = 'L2';
    end

    filePrefix = string(prefix) + "Casadi";
    Ffun = Function(['cartesian' tag 'Dynamics'],{t,y,par},{F});
    Afun = Function(['cartesian' tag 'STM'],{t,y,par},{A_STM});
    Ufun = Function(['cartesian' tag 'Direction'],{y,par},{uop});
    Hfun = Function(['cartesian' tag 'Hamiltonian'],{y,par},{Hop});
    Sfun = Function(['cartesian' tag 'Switching'],{y,par},{S});

    Ffun.save(char(filePrefix + "Dynamics.casadi"));
    Afun.save(char(filePrefix + "STM.casadi"));
    Ufun.save(char(filePrefix + "Direction.casadi"));
    Hfun.save(char(filePrefix + "Hamiltonian.casadi"));
    Sfun.save(char(filePrefix + "Switching.casadi"));
end
