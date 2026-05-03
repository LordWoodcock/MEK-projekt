clc; close all; clear all; 

% Konstanter
g = 9.82;
m = 70;      % Cyklist
mc = 10;     % Cykel
M = m + mc;
BS = 10; % broms sträcka i meter
v0 = 10; % initial hastighet i m/s

Ak=(10^(-3))^2*pi; %m^2 tvärsnittsarean av slangen
Ad=(0.05)^2*pi; %m^2 Arean mellan bromsok och bromscylinder

a= v0^2/(2*BS);
Fb = M*a;

%Kraft på hantaget
L1 = 0.10;
L2 = 0.02;
ds=0.0025; %Slangens radie
db=0.04; %Oket, arean mellan bromsbelägg och skiva
Umy=0.4; %Friktionstal, bromsbelägg och skiva

% rX är horisontellt avstånd från framaxeln till tyngdpunkten
% rY är höjden på tyngdpunkten
rXm = 0.5; rYm = 1.1; % Flyttade ner tyngdpunkten något för realism
rXc = 0.5; rYc = 0.3; 
R=0.3; %Hjulets radie
Rb=0.15; %Radie mellan hjulets mitt och bromsbelägget
L=1.2; %Cykelns längd

% Masscentrum (Tyngdpunkt)
rX_initial = (m*rXm + mc*rXc)/M;
rY_initial = (m*rYm + mc*rYc)/M;

Lb = L-R-rX_initial; %Avståndet från bakre hjulaxel till masscentrum
Lf = rX_initial-R; %Avståndet från främre hjulaxel till masscentrum

Fh = L1*(M*g*Lf)*ds^2*R/(L2*db^2*2*Umy*Rb*rY_initial); %kraft på hantaget

% Tröghetsmoment kring framaxeln (rotationpunkten)
I = M * ((1/3)*sqrt(rXc^2+rYc^2) + sqrt(rXm^2+rYm^2));

% Inställningar
    % Bromskraft i Newton
dt = 0.005;  % Tidssteg
a = 0;       % Startvinkel (radianer)
av = 0;      % Vinkelhastighet
alpha=0; %urspunglig vinkel acc
t = 0;
asave = [];
Mbsave = [];
Mmgsave = [];
glidning = [];

while a >= 0 && a < pi/2
    % Uppdatera koordinater för tyngdpunkten när cykeln roterar
    % Vi antar att cykeln roterar kring framhjulets kontaktpunkt
    current_rX = rX_initial * cos(a) - rY_initial * sin(a);
    current_rY = rX_initial * sin(a) + rY_initial * cos(a);
    
    % Moment som vill tippa cykeln (Bromskraft * höjd)
    Mb = Fb * current_rY;

    %Glidning 
    Nf=M*(g+(Lb*cos(a)-rY_initial*sin(a))*alpha-(rY_initial*cos(a)+Lb*sin(a))*av^2); %Normalkraft framhjul
    if Nf<Fb
        Mb=0; %När hjulet inte greppar marken får bromskraften ingen verkan
    end
    if abs(Fb/Nf)<=1
        glidning=[glidning,Fb/Nf];
    else
        glidning=[glidning,1];
    end

    % Moment som håller kvar cykeln (Tyngdkraft * horisontell hävarm)
    Mmg = M * g * current_rX;
    
    % Netto vridmoment
    Mtot = Mb - Mmg;
    
    % Acceleration (M = I * alpha)
    alpha = Mtot / I;
    
    % Euler-integration
    av = av + alpha * dt;
    a  = a + av * dt;
    
    % Spara data
    asave = [asave; a];
    Mbsave = [Mbsave,Mb];
    Mmgsave = [Mmgsave,Mmg];
    
    % om cykeln faller tillbaka (stannar på marken) å går inte vidare bakåt
    if a < 0 && av < 0
        break;
    end
end

Fk=Fb*Ak*L2/(Ad*L1); %Kraften i kolven, Ak=area kolven, Ad=area däck

% Visualisering
figure;
plot(asave * (180/pi),'o-') % Omvandla till grader för lättare tolkning
grid on
title('Cykelns vinkel vid kraftig inbromsning')
xlabel('Tidssteg (0.005s)')
ylabel('Vinkel (grader)')

figure;
plot(Mmg,Mb,'o-')
title('Momentet av gravitationen mot momenet av den retarderande kraften')
xlabel('Momentet av gravitationen')
ylabel('Momentet av retarderande kraften')

figure;
plot(glidning,'o-') % Omvandla till grader för lättare tolkning
grid on
title('Glidning unnder tidssteg')
xlabel('Tidssteg (0.005s)')
ylabel('bromskraft genom normalkraft på framhjulet, 1=glidning')

%Undersök även när masscentrum flyttas?

if max(asave) >= pi/2
    disp('Resultat: Du slog runt!')
else
    disp('Resultat: Bakhjulet lyfte kanske, men du slog inte runt.')
end

%Lägga till nått för att se hur mycket bakjulet lyfte med?!??

disp("Kraften du måste trycka på hantaget med")
disp(Fh)