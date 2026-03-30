%%PUNTO Preliminare
clear; close all; clc;

%Inizializzazione parametri
omega_plot_min = 1e-4;
omega_plot_max = 1e6;

r_s=1.5;
r_r=1.3;
K=200;
gamma=0.3;
beta=0.3;
alpha=0.2;
m_s=0.7;
m_r=0.15;

%Valori di equilibrio
n_s_e=100;
n_r_e=100;

%Parametri delle specifiche
A_d=60;
omega_d_max=0.05;
omega_d_min=0.00001;

A_n=90;
omega_n_max=10^6;
omega_n_min=10^4;

Mf_star=40;
S_star=0.07;
T_star=1;

% ampiezze gradini
WW = -20;
DD = -10;

% Frequenze segnali disturbo
omega_d = 0.0125;
omega_n = 10^4;


%Variabili simboliche
syms n_s n_r c_f; %n_s=stato1, n_r=stato2, c_f=ingresso, n_r=uscita


%% Punto 1

%Equazione di stato
x_punto = @(n_s,n_r,c_f) [ r_s*(1-(n_s+n_r)/K)*n_s - m_s*c_f*n_s - beta*n_s + gamma*n_r - alpha*c_f*n_s ;
                           r_r*(1-(n_s+n_r)/K)*n_r - m_r*c_f*n_r + beta*n_s - gamma*n_r + alpha*c_f*n_s ];

%Equazione di uscita
y = @(n_s,n_r,c_f) n_r;

%Uso funzione solve per trovare c_f_e
c_f_e = double(solve(x_punto(n_s_e, n_r_e, c_f) == [0;0], c_f));
y_e = double(y(n_s_e, n_r_e, c_f_e));

%Matrici A B C D del sistema linearizzato
A=[-1.05,-0.45;-0.35,-0.95];
B=[-90;5];
C=[0 1];
D=0;

%% PUNTO 2

%Definizione variabile simbolica
s=tf('s');
I=eye(2);

%Definizione della G(s)
GG=C*inv(s*I-A)*B+D;
GG=zpk(GG);

%% PUNTO 3
%---Mappatura specifiche

%Calcolo xi_star
logsq = (log(S_star))^2;
xi_star = sqrt(logsq/(pi^2+logsq));

%Ricavo il margine di fase minimo dipendente da xi_star
Mf_spec=100*xi_star;

%Trovo il vincolo sul margine di fase più restrittivo
Mf_min=max(Mf_star,Mf_spec);

%Ricavo omega_c_min e omega_c_max
omega_c_min=300/(Mf_min*T_star);
omega_c_max=omega_n_min;

%Grafico i vincoli
figure(1);
hold on;

%Specifica sul disturbo di uscita
Bnd_d_x = [omega_d_min; omega_d_max; omega_d_max; omega_d_min];
Bnd_d_y = [A_d; A_d; -600; -600];
patch1=patch(Bnd_d_x, Bnd_d_y,'r','FaceAlpha',0.2,'EdgeAlpha',0);

%Specifica sul disturbo di misura
Bnd_n_x = [omega_n_min; omega_n_max; omega_n_max; omega_n_min];
Bnd_n_y = [-A_n; -A_n; 300; 300];
patch2=patch(Bnd_n_x, Bnd_n_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);

%Specifica sulla pulsazione di taglio minima
Bnd_Ta_x = [omega_plot_min; omega_c_min; omega_c_min; omega_plot_min];
Bnd_Ta_y = [0; 0; -600; -600];
patch3=patch(Bnd_Ta_x, Bnd_Ta_y,'b','FaceAlpha',0.2,'EdgeAlpha',0);

%Grafico la GG
margin(GG,{omega_plot_min,omega_plot_max});

%Specifica sul margine di fase
patch_Mf_x = [omega_c_min; omega_c_max; omega_c_max; omega_c_min];
match_Mf_y = [Mf_min - 180; Mf_min - 180; -270; -270];
patch4=patch(patch_Mf_x, match_Mf_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);

%Titolo
title('Bode G(j\omega) con vicoli');

%Legenda dell'ampiezza
legend([patch1, patch2, patch3],'Vinc. disturbo di uscita', 'Vinc. disturbo di misura', 'Vinc. pulsazione di taglio minima','Location','southwest');
%Legenda della fase
legend([patch4],'Vinc. margine di fase','Location','southwest');

%---Sintesi del regolatore statico

%Regolatore
mu_s=5;
RR_s=mu_s/s;

%Definizione della GG_e
GG_e=RR_s*GG;

%Plot della G_e
figure(2);
hold on;
patch1=patch(Bnd_d_x, Bnd_d_y,'r','FaceAlpha',0.2,'EdgeAlpha',0);
patch2=patch(Bnd_n_x, Bnd_n_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);
patch3=patch(Bnd_Ta_x, Bnd_Ta_y,'b','FaceAlpha',0.2,'EdgeAlpha',0);
margin(GG_e,{omega_plot_min,omega_plot_max});
patch4=patch(patch_Mf_x, match_Mf_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);
title('Bode G_e(j\omega) con vicoli');
legend([patch1, patch2, patch3],'Vinc. disturbo di uscita', 'Vinc. disturbo di misura', 'Vinc. pulsazione di taglio minima','Location','southwest');
legend([patch4],'Vinc. margine di fase','Location','southwest');

%---Sintesi del regolatore dinamico
%Scenario B -> sintesi rete anticipatrice

%Attribuzione dei valori di Mf e omega_c
M_f_star=Mf_min+5;
omega_c_star=70;

%Calcolo di M_star e phi_star
mag_omega_c_star = abs(evalfr(GG_e,j*omega_c_star));
mag_omega_c_star_db = 20*log10(mag_omega_c_star);
arg_omega_c_star = rad2deg(angle(evalfr(GG_e,j*omega_c_star)));

M_star = 10^(-mag_omega_c_star_db/20);
phi_star = M_f_star + 5 - 180 - arg_omega_c_star;

%Calcolo di alpha_tau e tau
tau = (M_star - cos(phi_star*pi/180))/(omega_c_star*sin(phi_star*pi/180));
alpha_tau = (cos(phi_star*pi/180) - 1/M_star)/(omega_c_star*sin(phi_star*pi/180));

%Controllo sulla positività di alpha e tau
if min(tau, alpha_tau) < 0
    disp('ERRORE: alpha o tau negativi!');
    return;
end

%Sintesi rete anticipatrice
p=1/(1+s*2*10^-3); %Aggiunta di un polo
RR_d = ((1 + tau*s)/(1 + alpha_tau*s))*p;

%Definizione del regolatore completo
RR=RR_s*RR_d;

%---Funzione ad anello aperto
LL=RR*GG;

%Plot della LL
figure(3);
hold on;
patch1=patch(Bnd_d_x, Bnd_d_y,'r','FaceAlpha',0.2,'EdgeAlpha',0);
patch2=patch(Bnd_n_x, Bnd_n_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);
patch3=patch(Bnd_Ta_x, Bnd_Ta_y,'b','FaceAlpha',0.2,'EdgeAlpha',0);
margin(LL,{omega_plot_min,omega_plot_max});
patch4=patch(patch_Mf_x, match_Mf_y,'g','FaceAlpha',0.2,'EdgeAlpha',0);
title('Bode LL(j\omega) con vicoli');
legend([patch1, patch2, patch3],'Vinc. disturbo di uscita', 'Vinc. disturbo di misura', 'Vinc. pulsazione di taglio minima','Location','southwest');
legend([patch4],'Vinc. margine di fase','Location','southwest');

%% Punto 4_1 Risposta al gradino

% Definizione funzione di sensitività complementare
FF = LL/(1+LL);

% Risposta al gradino
figure(4);

T_simulation = 2*T_star;
[y_step,t_step] = step(WW*FF, T_simulation);

%Traccio il grafico
plot(t_step,y_step,'b');
hold on;

%Vincolo sulla sovraelongazione
Bnd_sov_x=[0,T_simulation,T_simulation,0];
Bnd_sov_y=[WW-3,WW-3,WW*(1+S_star),WW*(1+S_star)];
patch(Bnd_sov_x,Bnd_sov_y,'r','FaceAlpha',0.3,'EdgeAlpha',0.5);

%Vincolo sul tempo di assestamento all'5%
LV = abs(evalfr(WW*FF,1));

Bnd_T_x=[T_star,T_simulation,T_simulation,T_star];
Bnd_T_y1=[-LV*(1-0.05),-LV*(1-0.05),0,0];
Bnd_T_y2=[-LV*(1+0.05),-LV*(1+0.05),-LV-3,-LV-3];
patch(Bnd_T_x,Bnd_T_y1,'g','FaceAlpha',0.1,'EdgeAlpha',0.5);
patch(Bnd_T_x,Bnd_T_y2,'g','FaceAlpha',0.1,'EdgeAlpha',0.1);

%Imposto i limiti sull'asse y
ylim([WW-2,0]);

%Legenda
Legend_step = ["Risposta al gradino"; "Vincolo sovraelongazione"; "Vincolo tempo di assestamento"];
legend(Legend_step);

%% Punto 4_2 Risposta al disturbo di uscita

% Definizione funzione di sensitività
SS = 1/(1+LL);

% Definizione disturbo di uscita
tt = (0:1e-2:1e3);
dd=0;
for k=1:4
    dd=dd+2*sin(omega_d*k*tt);
end

y_d = lsim(SS,dd,tt);

% Grafico
figure(5);
hold on, grid on, zoom on;
plot(tt,dd,'m');
plot(tt,y_d,'b');
title("Comportamento disturbo di uscita");
legend('d(t)','y_d(t)');

%% PUNTO 4_3 Risposta a disturbo di misura

% Funzione di sensitività complementare già definita (FF)

% Definizione disturbo di misura
tt = 0:1e-5:2*1e-3;
nn=0;
for k=1:4
    nn=nn+sin(omega_n*k*tt);
end

y_n = lsim(FF,nn,tt);

% Grafico
figure(6);
hold on, grid on, zoom on;
plot(tt,nn,'m');
plot(tt,y_n,'b');
title("Comportamento disturbo di misura");
legend('n(t)','y_n(t)');
