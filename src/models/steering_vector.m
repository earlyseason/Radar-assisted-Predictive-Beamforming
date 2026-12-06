function a = steering_vector(theta, N)
%STEERING_VECTOR Half-wavelength ULA, paper equations (4)-(5).
% theta is in radians. The returned column vector has unit norm.
validateattributes(theta, {'numeric'}, {'scalar','real','finite'});
validateattributes(N, {'numeric'}, {'scalar','integer','positive'});
m = (0:N-1).';
a = exp(-1i*pi*m*cos(theta)) / sqrt(N);
end
