function [tHistory, yHistory] = propagateCartesianL2(lambda0, X0, m0, TOF, paramVector)

    z0 = [X0; m0; lambda0];
    Phi = eye(14);
    y0 = [z0; Phi(:)]; % 14 + 14*14 = 210 components

    options = odeset("RelTol",1e-13,"AbsTol",1e-13);

    [tHistory, yHistory] = ode113(@(t,y) augmentedCartesianL2(t,y,paramVector), ...
        [0,TOF], y0, options);
end

function ydot = augmentedCartesianL2(t,y,paramVector)
    z = y(1:14);
    Phi = reshape(y(15:end),14,14);

    zdot = cartesianL2Dynamics(t,z,paramVector);
    A = cartesianL2STM(t,z,paramVector);
    Phidot = A*Phi;

    ydot = [zdot; Phidot(:)];
end
