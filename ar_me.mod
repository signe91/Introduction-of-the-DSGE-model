% variabes endogenes

/*
ssssssssssssssssssssss
ssssssssssssssssssss
sssssssssssssssssss
*/

var a g w k l y r c pi T p I;
var eR R; 
varexo e_a e_g e_r e_y;
parameters sigma gamma alpha tauw rho_a rho_g phi
           rho_r  phi_pi phi_y delta;


sigma     = 1.5;
gamma     = 0.75;
alpha     = 0.3;
tauw      = 0.2;
rho_a     = 0.75;
rho_g     = 0.75;
%phi       = 0.5;
phi       = 0;

rho_r    = 0.75;
%phi_R    = 0.3;
phi_pi   = 0.3;
phi_y    = 0.3;
delta    = 0.2;

model(linear);

a = rho_a*a(-1) + e_a;
g = rho_g*g(-1) + e_g;
T = tauw*y + e_y;
w = alpha*a + (1-alpha)*(k-l);
r = alpha*a - alpha*(k-l);
y = alpha*a + (1-alpha)*k + alpha*l;
y = g + c + I;
g = (1-phi)*T;
l = -(sigma/gamma)*c + (1/gamma)*w;
c = c(+1) - (1/sigma)*(r- pi);
pi = p - p(-1);
eR = rho_r*eR(-1) + e_r;
R = (1-rho_r)*R(-1) + rho_r*( phi_pi*pi + phi_y*y) + eR ; 
I = k(+1) - (1-delta)*k;
 
end;

shocks;

var e_a ; stderr 0.10;
var e_g ; stderr 0.10;
var e_r ; stderr 0.10;
var e_y ; stderr 0.10;


end;

stoch_simul(order=1,irf=30);


