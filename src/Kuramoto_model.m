% The function simulates a system of coupled Kuramoto oscillators.
%It takes as input:
% omega: natural angular frequencies
% theta0: initial phases
% G: coupling weight matrix
% K: global coupling constant
% fs: sampling frequency
% T: simulation duration
% options: optional numerical solver settings
%It returns:
% t: time vector
% theta: oscillator phases
% X: synthetic multichannel signals
% R: Kuramoto order parameter

function [t, theta, X, R] = Kuramoto_model(omega, theta0, G, K, fs, T, options)

if nargin < 7
    options = odeset();
end

N = fs*T;
t = linspace(0, T-1/fs, N).';

[~, theta] = ode45( @(t,theta) Kuramoto_ode(t,theta,omega,G,K), t, theta0, options);

X = sin(theta);

R = abs(mean(exp(1i.*theta),2));
end