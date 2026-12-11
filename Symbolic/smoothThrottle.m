function [delta, ddeldS] = smoothThrottle(S, rho, method)
% Outputs smoothed delta and it's partial w.r.t Switching function
    if method == "tanh"
        delta = 0.5 * (1 + tanh(S/rho));
        ddeldS = 0.5/rho * sech(S/rho)^2;
    elseif method =="L2-norm"
        delta = 0.5 * (1 + S/sqrt(S^2 + rho^2));
        ddeldS = 0.5 * rho^2/(S^2 + rho^2)^(3/2);
    else
        error("Incorrect Method. Use tanh or L2-norm.")
    end
end
