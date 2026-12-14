function buildMEE(method, prefix)
    NofStates = 7; % 6 for MEE states and 1 for mass

    syms t p f g h k L ux uy uz m T_max c rho
    delta = sym('delta', 'real'); % Declare the throttle symbol explicitly.
    mu = sym('mu', 'real'); % Declare the gravitational parameter explicitly.

    X = [p; f; g; h; k; L];
    X_a = [X; m];

    P = sym('P',[NofStates-1,1],'real'); % Lambda
    Pm = sym('Pm',1,'real'); % Lambda_m
    P_a = [P; Pm];

    % Dynamic equations
    alpha = [ux; uy; uz];

    s2 = 1 + h^2 + k^2;
    cL = cos(L); sL = sin(L); rootp = sqrt(p);
    q = 1 + f*cL + g*sL;

    A = [zeros(1,5), sqrt(p)*(q/p)^2]';
    B = sym(zeros(6,3));
    B(1,2) = 2*p/q*rootp;
    B(2,:) = [rootp*sL, rootp/q*((q+1)*cL +f), -rootp*g/q*(h*sL - k*cL)];
    B(3,:) = [-rootp*cL, rootp/q*((q+1)*sL +g), rootp*f/q*(h*sL - k*cL)];
    B(4,3) = rootp*s2*cL/(2*q);
    B(5,3) = rootp*s2*sL/(2*q);
    B(6,3) = rootp*(h*sL-k*cL)/q;

    Xdot = A + T_max/m*delta*B*alpha;
    mdot = -T_max/c*delta;

    X_adot = [Xdot; mdot];

    Lagrangian = T_max/c * delta;

    % Hamiltonian
    H = Lagrangian +P.'*Xdot + Pm*mdot;

    % Co-state odes
    pdot = -jacobian(H,X).';
    pmdot = -jacobian(H,m);
    p_adot = [pdot; pmdot];

    % Optimal control
    uop = -B'*P/norm(B'*P); % analytical expression for alpha*

    F = [X_adot;p_adot];
    F = subs(F,alpha,uop); % Substitute alpha* into alpha for dynamics F
    Hop = subs(H,alpha,uop);  % Substitute u* into u for Hamiltonian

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
