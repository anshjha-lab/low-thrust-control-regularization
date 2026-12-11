function [X_mee, X_oe] = cartesian2mee(X_cart, mu)
%CARTESIAN2MEE Converts cartesian coordinates into MEE and Classical OE
    X_oe = cartesian2oe(X_cart,mu); % Cartesian to Classical OE elements
    X_mee = oe2mee(X_oe); % Classical OE to MEE elements
end
