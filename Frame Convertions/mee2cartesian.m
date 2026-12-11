function X_cart = mee2cartesian(X_mee, mu)
%MEE2CARTESIAN Convert prograde MEE [p;f;g;h;k;L] to inertial [r;v].
%   Length and time units must be consistent with mu.

    p = X_mee(1);
    f = X_mee(2);
    g = X_mee(3);
    h = X_mee(4);
    k = X_mee(5);
    L = X_mee(6);

    cL = cos(L);
    sL = sin(L);
    w = 1 + f*cL + g*sL;
    s2 = 1 + h^2 + k^2;

    F = [1 + h^2 - k^2; 2*h*k; -2*k]/s2;
    G = [2*h*k; 1 - h^2 + k^2; 2*h]/s2;

    r = (p/w)*(cL*F + sL*G);
    v = sqrt(mu/p)*(-(sL + g)*F + (cL + f)*G);
    X_cart = [r; v];
end
