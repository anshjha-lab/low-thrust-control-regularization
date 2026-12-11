function plotContinuationControls(results, method, massUnit)
%PLOTCONTINUATIONCONTROLS Compare stored controls across continuation stages.
    figure("Name", "Rho continuation controls");
    tiledlayout(3,1);
    nexttile; hold on; grid on;
    for k = 1:numel(results)
        plot(results(k).timeTU, results(k).delta, "LineWidth", 1.2, ...
            "DisplayName", "\rho = " + num2str(results(k).rho, "%.0e"));
    end
    ylabel("Throttle \delta"); ylim([-0.05 1.05]);
    title(method + " continuation");
    legend("Location", "bestoutside");

    nexttile; hold on; grid on;
    for k = 1:numel(results)
        plot(results(k).timeTU, results(k).switchingFunction, "LineWidth", 1.2, ...
            "DisplayName", "\rho = " + num2str(results(k).rho, "%.0e"));
    end
    yline(0,"k:","HandleVisibility","off");
    xlabel("Time from departure (TU)");
    ylabel("Switching function S");

    nexttile; grid on;
    semilogx([results.rho], [results.finalMass]*massUnit, "o-", "LineWidth", 1.2);
    xlabel("Smoothing parameter \rho");
    ylabel("m_f (kg)");
end
