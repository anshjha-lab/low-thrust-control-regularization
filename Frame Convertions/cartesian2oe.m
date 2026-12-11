function X_oe = cartesian2oe(X_cart, mu)
%CARTESIAN2OE Converts cartesian coordinates into Classical OE
%   Inputs:
%       - X_cart: Inertial States [x; y; z; vx; vy; vz]
%       - mu: Celestial body GM constant
%   Outputs:
%       - oe: Classical orbital elements as follows:
%           - a: Orbit semi-major axis
%           - e: Orbit eccentricity
%           - i: Orbit inclination in radians
%           - RAAN: Orbit right ascension of the ascending node in radians
%           - argPeri: Orbit argument of periapsis in radians
%           - f: Orbit true anomaly in radians

% Extract cartesian coordinates
    rVec = X_cart(1:3);
    vVec = X_cart(4:6);

% Calculate radius, speed, and angular momentum
    r = norm(rVec);
    v = norm(vVec);

    hVec = cross(rVec, vVec);
    h = norm(hVec);

    if h <= 1e-12*r*v
        error("Angular momentum is nearly zero; orbital plane is undefined.")
    end

% Calculate semi-major axis
    aInv = 2/r - (v^2)/mu;
    if abs(aInv) < 1e-12*(2/r + v^2/mu) % orbit is relatively parabolic, a is "infinity"
        a = Inf;
    else
        a = 1/aInv;
    end

% Calculate eccentricity and inclination
    eVec = cross(vVec, hVec)/mu - rVec/r;
    e = norm(eVec);
    i = acos(hVec(3)/h); %[0, pi/2] range

    zHat = [0; 0; 1];
    nVec = cross(zHat, hVec);
    n = norm(nVec);
    hHat = hVec / h;

    if n > 1e-12*h
        RAAN = atan2(nVec(2), nVec(1));
    else
        RAAN = 0;  % Equatorial orbit: node direction is undefined
    end

    if e > 1e-12
        if n > 1e-12*h
            % Angle from ascending node to periapsis
            argPeri = atan2(dot(cross(nVec, eVec), hHat), dot(nVec, eVec));
        else
            % Equatorial: use longitude of periapsis
            argPeri = atan2(eVec(2), eVec(1));
        end

        % Angle from periapsis to current position
        f = atan2( dot(cross(eVec, rVec), hHat), dot(eVec, rVec));

    else
        argPeri = 0;  % Circular orbit: periapsis is undefined

        if n > 1e-12*h
            % Circular and inclined: argument of latitude
            f = atan2(dot(cross(nVec, rVec), hHat), dot(nVec, rVec));
        else
            % Circular and equatorial: true longitude
            f = atan2(rVec(2), rVec(1));
        end
    end

    % Wrap all angles to be in [0,2*pi] range
    RAAN    = mod(RAAN,    2*pi);
    argPeri = mod(argPeri, 2*pi);
    f       = mod(f,       2*pi);

    X_oe = [a; e; i; RAAN; argPeri; f];
end
