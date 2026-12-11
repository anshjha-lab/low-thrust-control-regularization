function plotCartesianTransfer(dynamics, direction, lambda0, BC, params, odeOptions, method)
%PLOTCARTESIANTRANSFER Plot a feasible Cartesian transfer and its controls.
% Earth and Dionysus curves are two-body reference orbits initialized from
% the supplied departure and arrival boundary states, respectively.

    z0 = [BC.X0; BC.m0; lambda0];
    transfer = ode113(@(t,z) dynamics(t,z,params), [0 BC.TOF], z0, odeOptions);

    nSamples = 800;
    t = linspace(0, BC.TOF, nSamples);
    Z = deval(transfer, t);

    primerNorm = vecnorm(Z(11:13,:), 2, 1);
    S = params(3) .* primerNorm ./ Z(7,:) + Z(14,:) - 1;
    if method == "tanh"
        throttle = 0.5 * (1 + tanh(S ./ params(4)));
    elseif method == "L2-norm"
        throttle = 0.5 * (1 + S ./ sqrt(S.^2 + params(4)^2));
    else
        error("Unknown smoothing method: %s", method);
    end

    figure("Name", "Throttle and switching function");
    tiledlayout(2,1);
    nexttile;
    plot(t, throttle, "LineWidth", 1.5);
    ylabel("Throttle \delta"); ylim([-0.05 1.05]); grid on;
    title(method + " smoothing, \rho = " + num2str(params(4), "%.3g"));
    nexttile;
    plot(t, S, "LineWidth", 1.5); hold on;
    yline(0, "k:");
    xlabel("Time from departure (TU)");
    ylabel("Switching function S"); grid on;

    % Reference heliocentric two-body orbits over the transfer interval.
    earth = ode113(@(t,x) twoBody(t,x,params(1)), ...
        [0 BC.TOF], BC.X0, odeOptions);
    dionysus = ode113(@(t,x) twoBody(t,x,params(1)), ...
        [BC.TOF 0], BC.Xf, odeOptions);
    rEarth = deval(earth, t);
    rDionysus = deval(dionysus, t);

    figure("Name", "Earth-to-Dionysus trajectory");
    hold on;
    plot3(rEarth(1,:), rEarth(2,:), rEarth(3,:), ...
        "Color", [0.2 0.45 0.9], "LineWidth", 0.9, ...
        "DisplayName", "Earth two-body orbit");
    plot3(rDionysus(1,:), rDionysus(2,:), rDionysus(3,:), ...
        "Color", [0.15 0.6 0.3], "LineWidth", 0.9, ...
        "DisplayName", "Dionysus two-body orbit");
    plot3(Z(1,:), Z(2,:), Z(3,:), "k", "LineWidth", 1.8, ...
        "DisplayName", "Spacecraft transfer");
    plot3(0,0,0,"o","MarkerFaceColor",[1 0.7 0],"MarkerEdgeColor","k", ...
        "DisplayName","Sun");
    plot3(BC.X0(1),BC.X0(2),BC.X0(3),"o", ...
        "MarkerFaceColor",[0.2 0.45 0.9],"MarkerEdgeColor","k", ...
        "DisplayName","Earth at departure");
    plot3(BC.Xf(1),BC.Xf(2),BC.Xf(3),"o", ...
        "MarkerFaceColor",[0.15 0.6 0.3],"MarkerEdgeColor","k", ...
        "DisplayName","Dionysus at arrival");

    % Arrow lengths display throttle times the optimal steering direction.
    % The scale below is visual (AU per unit throttle), not physical thrust.
    arrowScale = 0.12;
    arrowIndices = round(linspace(1,nSamples,35));
    arrowInLegend = false;
    for idx = arrowIndices
        if primerNorm(idx) < 1e-12 || throttle(idx) < 1e-3
            continue
        end
        u = direction(Z(:,idx), params);
        arrow = arrowScale * throttle(idx) * u(:);
        hArrow = quiver3(Z(1,idx),Z(2,idx),Z(3,idx), ...
            arrow(1),arrow(2),arrow(3),0,"r", ...
            "LineWidth",1.1,"MaxHeadSize",0.8);
        if ~arrowInLegend
            hArrow.DisplayName = "Thrust direction \alpha^*\delta (scaled)";
            arrowInLegend = true;
        else
            hArrow.HandleVisibility = "off";
        end
    end
    xlabel("x (AU)"); ylabel("y (AU)"); zlabel("z (AU)");
    title("Earth-to-Dionysus, " + method + ", \rho = " + num2str(params(4), "%.3g"));
    axis equal; grid on; view(30,22); legend("Location","bestoutside");
end

function xdot = twoBody(~, x, mu)
    r = x(1:3);
    xdot = [x(4:6); -mu*r/norm(r)^3];
end
