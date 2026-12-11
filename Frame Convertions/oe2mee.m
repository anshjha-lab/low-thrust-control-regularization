function X_mee = oe2mee(X_oe)
%OE2MEE Converts Classical orbital elements into MEE
    a = X_oe(1); e = X_oe(2); i = X_oe(3);
    RAAN = X_oe(4); argPeri = X_oe(5); theta = X_oe(6);

    p = a*(1-e^2);
    f = e*cos(argPeri+RAAN);
    g = e*sin(argPeri+RAAN);
    h = tan(i/2)*cos(RAAN);
    k = tan(i/2)*sin(RAAN);
    L = theta + argPeri + RAAN;
    L = mod(L, 2*pi); % [0, 2*pi] range

    X_mee = [ p; f; g; h; k; L];
end
