function plotMEETransfer(dynamics, direction, switching, lambda0, ...
        BCmee, BCcart, params, odeOptions, method)
%PLOTMEETRANSFER Plot an MEE solution in inertial Cartesian coordinates.
%   direction returns the control direction in the radial/transverse/normal
%   frame. Arrows show delta times that direction in the inertial frame.

    z0 = [BCmee.X0; BCmee.m0; lambda0];
    transfer = ode113(@(t,z) dynamics(t,z,params), ...
        [0 BCmee.TOF], z0, odeOptions);

    nSamples = 800;
    t = linspace(0, BCmee.TOF, nSamples);
    Z = deval(transfer,t);
    Xcart = zeros(6,nSamples);
    S = zeros(1,nSamples);
    for idx = 1:nSamples
        Xcart(:,idx) = mee2cartesian(Z(1:6,idx),params(1));
        S(idx) = switching(Z(:,idx),params);
    end
    throttle = arrayfun(@(s) smoothThrottle(s,params(4),method),S);

    x0Check = mee2cartesian(BCmee.X0,params(1));
    xfCheck = mee2cartesian(BCmee.Xf,params(1));
    conversionError = max([norm(x0Check-BCcart.X0), ...
                           norm(xfCheck-BCcart.Xf)]);
    if conversionError > 1e-8
        warning('MEE/Cartesian boundary conversion discrepancy: %.3e', ...
            conversionError);
    end

    figure('Name','MEE throttle and switching function');
    tiledlayout(2,1);
    nexttile;
    plot(t,throttle,'LineWidth',1.5);
    ylabel('Throttle \delta'); ylim([-0.05 1.05]); grid on;
    title(method + " smoothing, \rho = " + num2str(params(4),'%.3g'));
    nexttile;
    plot(t,S,'LineWidth',1.5); hold on;
    yline(0,'k:');
    xlabel('Time from departure (TU)');
    ylabel('Switching function S'); grid on;

    earth = ode113(@(t,x) twoBody(t,x,params(1)), ...
        [0 BCcart.TOF], BCcart.X0, odeOptions);
    dionysus = ode113(@(t,x) twoBody(t,x,params(1)), ...
        [BCcart.TOF 0], BCcart.Xf, odeOptions);
    rEarth = deval(earth,t);
    rDionysus = deval(dionysus,t);

    figure('Name','MEE transfer in Cartesian coordinates');
    hold on;
    plot3(rEarth(1,:),rEarth(2,:),rEarth(3,:), ...
        'Color',[0.2 0.45 0.9],'LineWidth',0.9, ...
        'DisplayName','Earth two-body orbit');
    plot3(rDionysus(1,:),rDionysus(2,:),rDionysus(3,:), ...
        'Color',[0.15 0.6 0.3],'LineWidth',0.9, ...
        'DisplayName','Dionysus two-body orbit');
    plot3(Xcart(1,:),Xcart(2,:),Xcart(3,:),'k','LineWidth',1.8, ...
        'DisplayName','Spacecraft transfer');
    plot3(0,0,0,'o','MarkerFaceColor',[1 0.7 0], ...
        'MarkerEdgeColor','k','DisplayName','Sun');
    plot3(BCcart.X0(1),BCcart.X0(2),BCcart.X0(3),'o', ...
        'MarkerFaceColor',[0.2 0.45 0.9],'MarkerEdgeColor','k', ...
        'DisplayName','Earth at departure');
    plot3(BCcart.Xf(1),BCcart.Xf(2),BCcart.Xf(3),'o', ...
        'MarkerFaceColor',[0.15 0.6 0.3],'MarkerEdgeColor','k', ...
        'DisplayName','Dionysus at arrival');

    arrowScale = 0.12; % Visual AU per unit throttle, not physical thrust.
    arrowIndices = round(linspace(1,nSamples,35));
    arrowInLegend = false;
    for idx = arrowIndices
        if throttle(idx) < 1e-3
            continue
        end
        r = Xcart(1:3,idx);
        v = Xcart(4:6,idx);
        eR = r/norm(r);
        eN = cross(r,v);
        eN = eN/norm(eN);
        eT = cross(eN,eR);
        alphaRTN = direction(Z(:,idx),params);
        alphaInertial = eR*alphaRTN(1) + ...
            eT*alphaRTN(2) + eN*alphaRTN(3);
        arrow = arrowScale*throttle(idx)*alphaInertial;
        hArrow = quiver3(r(1),r(2),r(3),arrow(1),arrow(2),arrow(3),0,'r', ...
            'LineWidth',1.1,'MaxHeadSize',0.8);
        if ~arrowInLegend
            hArrow.DisplayName = 'Thrust direction \alpha^*\delta (scaled)';
            arrowInLegend = true;
        else
            hArrow.HandleVisibility = 'off';
        end
    end
    xlabel('x (AU)'); ylabel('y (AU)'); zlabel('z (AU)');
    title("Earth-to-Dionysus, " + method + ", \rho = " + ...
        num2str(params(4),'%.3g'));
    axis equal; grid on; view(30,22); legend('Location','bestoutside');
end

function xdot = twoBody(~,x,mu)
    r = x(1:3);
    xdot = [x(4:6); -mu*r/norm(r)^3];
end
