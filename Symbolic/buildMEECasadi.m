function buildMEECasadi(method, prefix)
%BUILDMEECASADI Save MEE dynamics and derivatives as CasADi Functions.

    import casadi.*

    t = SX.sym('t');
    y = SX.sym('y',14); % [p f g h k L m lambda(1:7)]
    par = SX.sym('par',4); % [mu T_max c rho]

    X = y(1:6);
    m = y(7);
    X_a =[X;m];

    P = y(8:13);
    Pm = y(14);
    T_max = par(2);
    c = par(3);
    rho = par(4);

    alpha = SX.sym('alpha',3);
    delta = SX.sym('delta');

    p = X(1); f = X(2); g = X(3);
    h = X(4); k = X(5); L = X(6);

    % Dynamics
    s2 = 1 + h^2 + k^2;
    cL = cos(L); sL = sin(L); rootp = sqrt(p);
    q = 1 + f*cL + g*sL;

    A = SX(6,1);
    A(6) = sqrt(p)*(q/p)^2;
    B = SX(6,3);
    B(1,2) = 2*p/q*rootp;
    B(2,:) = [rootp*sL, rootp/q*((q+1)*cL+f), -rootp*g/q*(h*sL-k*cL)];
    B(3,:) = [-rootp*cL, rootp/q*((q+1)*sL+g), rootp*f/q*(h*sL-k*cL)];
    B(4,3) = rootp*s2*cL/(2*q);
    B(5,3) = rootp*s2*sL/(2*q);
    B(6,3) = rootp*(h*sL-k*cL)/q;

    Xdot = A + (T_max/m)*delta*B*alpha;
    mdot = -(T_max/c)*delta;
    stateDot = [Xdot; mdot];

    %Hamiltonian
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
    Ffun = Function(['mee' tag 'Dynamics'],{t,y,par},{F});
    Afun = Function(['mee' tag 'STM'],{t,y,par},{A_STM});
    Ufun = Function(['mee' tag 'Direction'],{y,par},{uop});
    Hfun = Function(['mee' tag 'Hamiltonian'],{y,par},{Hop});
    Sfun = Function(['mee' tag 'Switching'],{y,par},{S});

    Ffun.save(char(filePrefix + "Dynamics.casadi"));
    Afun.save(char(filePrefix + "STM.casadi"));
    Ufun.save(char(filePrefix + "Direction.casadi"));
    Hfun.save(char(filePrefix + "Hamiltonian.casadi"));
    Sfun.save(char(filePrefix + "Switching.casadi"));
end
