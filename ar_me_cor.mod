var a g w k l y r c pi T p I;
var eR R;
var Y_C R_C G_C; 
varexo e_a e_g e_r e_y;
parameters sigma gamma alpha tauw rho_a rho_g phi
           rho_r phi_pi phi_y delta ;


sigma     = 1.5;
gamma     = 0.75;
alpha     = 0.3;
tauw      = 0.2;
rho_a     = 0.75;
rho_g     = 0.75;
phi       = 0.5;
%phi       = 0;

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

Y_C  = y-y(-1);
G_C  = g-g(-1);
R_C  = R-R(-1); 
end;

shocks;

var e_a ; stderr 0.10;
var e_g ; stderr 0.10;
var e_r ; stderr 0.10;
var e_y ; stderr 0.10;

end;

%stoch_simul(order=1,irf=30);



estimated_params;

// parametres
    
sigma, normal_pdf, 1.5,0.125;
delta, normal_pdf, 0.25, 0.125;
gamma, normal_pdf, 0.75,0.125;
alpha, normal_pdf, 0.3, 0.0125;
tauw,   normal_pdf, 0.2, 0.125;
%phi,   normal_pdf, 0.8,  0.125;

%phi_R,    normal_pdf, 0.3,     0.125;
phi_pi,   normal_pdf, 0.3,     0.125;
phi_y,    normal_pdf, 0.3,     0.125;

stderr e_a,inv_gamma_pdf, 0.10, 2;
stderr e_g,inv_gamma_pdf, 0.10, 2;
stderr e_r,inv_gamma_pdf, 0.10, 2;
stderr e_y,inv_gamma_pdf, 0.10, 2;
end;

varobs

Y_C 
G_C
R_C
;

%identification(prior_mc = 200,lik_init = 3 , 
%graph_format=(eps,fig));

data_estim   = dseries('data_CEMAC.xls', '1996Q1');
data           (series= data_estim, first_obs = 1996Q1, last_obs = 2021Q1);
disp('First date is $1996Q1')


estimated_params_init( use_calibration );
end;


estimation(order = 1,
mh_replic = 5000, mh_nblocks=2, mh_jscale=0.5, lik_init = 3, 
mode_check,contemporaneous_correlation, mh_drop = 0.6, irf = 30,
bayesian_irf, filtered_vars, smoother,mode_compute = 4 ,
 tex)  
Y_C 
R_C
G_C	
;

shock_groups(name=group1);

Productivite       =  e_a,  e_y;
Depense            =  e_g;
monetaire          =  e_r; 

end;

                        

shock_decomposition (use_shock_groups=group1)

Y_C 
;

stoch_simul(order=1,irf=30);

model_comparison(marginal_density = laplace) ar_me(0.5), ar_me_cor(0.5);


write_latex_original_model;
write_latex_static_model;
write_latex_dynamic_model(write_equation_tags);
write_latex_parameter_table;
write_latex_definitions;
%write_latex_steady_state_model;
collect_latex_files;


 
