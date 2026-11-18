Nscale = 2;

% Choose the smoothing parameter M which is the order of the AR model
% that describes the correlation function. M=2 corresponds to SOAR.
% For M>~ 10 the correlation is approximately Gaussian.

M = [4,20];

% Choose Daley decorrelation length scales (km).

D = [30,90];

% Choose weights (gamma_p in equation(2)).

wgt = [0.8,0.2];

% d=dimension of the system. In this example d=2.

d = 2;
nu = M-d/2;

% Compute the length scale factors according to L^2=D^2/(2M-d-2);

denom = (2.*(M-2));
numer = D.*D;
L = sqrt(numer ./ denom);

% Examples

Lrange = 300;                 % Ploting range in km.
Nrange = 200;                 % Number of points in range Lrange
dr = Lrange / Nrange;
r = dr:dr:Lrange;

% Compute each correlation function C and the sum Ctotal.

for ns=1:Nscale
  z = r./L(ns);
  fac = 2^(1-nu(ns))/gamma(nu(ns));
  C = fac.*(z.^nu(ns).*besselk(nu(ns),z));
  Cs(:,ns) = C;
  if (ns == 1)
    Ctotal = zeros(size(C));
  end
  Ctotal = Ctotal + wgt(ns) .* C;
end

% Plot each correlation function and the sum.

for ns=1:Nscale
 iplt = mod(ns-1,Nscale);
  if (iplt == 0)
    ipp=0;
  end
  ipp = ipp + 1;
end

figure

h=plot(r, Cs(:,1), 'r',                  ...
       r, Cs(:,2), 'b',                  ...
       r, Ctotal,  'k', 'LineWidth', 2);
grid on;
legend('D=30 km, M=4,  Weight=0.8',      ...
       'D=90 km, M=20, Weight=0.2',      ...
       'C Total');
xlabel('r (km)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('C(r)',   'FontSize', 14, 'FontWeight', 'bold');
