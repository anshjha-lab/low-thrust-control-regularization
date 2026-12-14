function buildCartesian(method, prefix)
    NofStates = 7; % 6 for pos/vel and 1 for mass

    syms t x y z vx vy vz ux uy uz m T_max c rho
    delta = sym('delta', 'real'); % Declare the throttle symbol explicitly.
    mu = sym('mu', 'real'); % Declare the gravitational parameter explicitly.

    X = [x; y; z; vx; vy; vz];
    X_a = [X; m];

    P = sym('P',[NofStates-1,1],'real'); % Lambda
    Pm = sym('Pm',1,'real'); % Lambda_m
    P_a = [P; Pm];

    % Dynamic equations
    r_vec = [x; y; z];
    v_vec = [vx; vy; vz];
    alpha = [ux; uy; uz];
    r = norm(r_vec);

    A = [v_vec; -mu/r^3*r_vec];
    B = zeros(6,3);
    B(4:6,:) = eye(3);

    Xdot = A + T_max/m*delta*B*alpha;
    mdot = -T_max/c*delta;

    X_adot = [Xdot; mdot];

    Lagrangian = T_max/c * delta;

    % Hamiltonian
    H = Lagrangian +P'*Xdot + Pm*mdot;

    % Co-state odes
    pdot = -jacobian(H,X).';
    pmdot = -jacobian(H,m);
    p_adot = [pdot; pmdot];

    % Optimal control
    uop = -B'*P/norm(B'*P); % analytical expression for alpha*

    F = [X_adot;p_adot];
    F = subs(F,alpha,uop); % Substitute alpha* into alpha for dynamics F
    Hop = subs(H,alpha,uop);  % Substitute alpha* into alpha for Hamiltonian

    % Call delta
    S = c*norm(B'*P)/m + Pm - 1;
    [deltaSmooth,~] = smoothThrottle(S, rho, method);
    F = simplify(subs(F,delta,deltaSmooth)); % Sub in delta_smooth
    Hop = simplify(subs(Hop,delta,deltaSmooth)); % Sub in delta_smooth

    Z = [X_a; P_a];
    params = [mu, T_max, c, rho];

    % Generate A matrix for STM Differential Equation (Phi_dot = A * Phi)
    A_STM = jacobian(F,Z);

    matlabFunction(F,       'File', prefix + "Dynamics",   'Vars', {t,Z,params});
    matlabFunction(uop,     'File', prefix + "Direction",  'Vars', {Z,params});
    matlabFunction(Hop,     'File', prefix + "Hamiltonian",'Vars', {Z,params});
    matlabFunction(A_STM,   'File', prefix + "STM",        'Vars', {t,Z,params});
    matlabFunction(S,       'File', prefix + "Switching",  'Vars', {Z,params});

end
