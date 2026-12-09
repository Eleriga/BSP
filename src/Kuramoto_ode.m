% The function calculates the time derivatives of the phases
% of all oscillators according to the Kuramoto model.
% It takes as input:
% t: current simulation time
% theta: current phase vector of the oscillators
% omega: vector of natural angular frequencies
% G: coupling weight matrix
% K: global coupling constant
% It returns:
% dtheta: vector containing the time derivatives of the
% phases of all oscillators

function dtheta = kuramoto_ode(t, theta, omega, G, K)

M = length(theta);
dtheta = zeros(M,1);

for i = 1:M
    coupling = sum(G(i,:) .* sin(theta.' - theta(i)));
    dtheta(i) = omega(i) + (K/M)*coupling;
end

end
