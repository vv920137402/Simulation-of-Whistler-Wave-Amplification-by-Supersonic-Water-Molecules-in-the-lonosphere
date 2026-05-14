height = READdate(:,1);
Neh = READdate(:,2);
%Neh = Neh .* 10.^6;
%READdate = [height Neh];
%save READdate300.mat READdate
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
E0 = 8.854 .* 10.^(-12);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
arf = 0.08;
beta = 4.2 .* 10.^(-6);
c = 3 .* 10.^8;
uc = 4 .* 10.^3;
vt = 0.1 .* 10.^3;
mi = 16;
mr = 18;
WLH = (Wpih.^2 .* Wce.^2 ./ (Wpeh.^2 + Wce.^2)).^0.5;
% ven = 9.32 .* 10.^(-12) .* N2 .* (1 - 3.44 .* 10.^(-5) .* Teh) + 1.21 .* 10.^(-10) .* O2 .* (1 + 2.15 .* 10.^(-12) .* Teh .^0.5) .* Teh + 5.49 .* 10.^(-10) .* O .* Teh.^(0.5);
% vei = 54 .* Neh ./ Teh.^1.5 ./ 10.^6;
% veh = ven + vei;
% rLHh = 0.5 .* veh .* (1 - WLH.^2 ./ W0.^2 + WLH.^2 ./ (Wce .* Wci));

%sintheta方程求解2
W0 = 2 .* pi .* [30000 : 100 : 60000];
f0 = [30000 : 100 : 60000]';
kc= W0 ./ uc;
% De1 = Wpe.^2 ./ Wce.^2;
% De2 = Wpe.^2 ./ W0.^2;
% Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
% Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
%a = Wpe.^2 ./ W.^2;
%b = Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W.^2;
%c = 1 - (1 - arf) .* Wpi.^2 ./ W.^2 - arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W.^2 .* vt.^1.5);
%sintheta2 = (-b + (b.^2 - 4 .* a .* c).^0.5) ./ (2 .* a);
%sintheta2 = (-1 + De2 + Di1 + Di2) ./ (De1 + De2);
%sintheta = (sintheta2).^0.5;
rz = [];
kpz = [];
kcz = [];
W0z = [];
sinthetaz = [];
Ne = Neh(81,:);
Wpe = Wpeh(81,:);
Wpi = Wpih(81,:);
for arf = 0 : 0.001 : 0.1
    %Wpe = Wpe(81,:);
    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
    Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);

%E = 1 + Wpe.^2 .* sintheta.^2 ./ (k0.^2 .* c.^2);
%y = 1 + Wpe.^2 .* sintheta.^2 ./ Wce.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
    Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
    Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
%yg = -2 .* Wpe.^4 .* sintheta.^4 .* uc.^2 ./ (Wce.^2 .* W0.^3 .* c.^2 .* (1 + beta));
%Er_g = yg + De2g .* (1 - sintheta.^2) + Di1g + Di2g;
%Ei = arf .* (mi ./ mr) .* Wpi.^2 ./ (4 .* ((k0 .* sintheta).^2 .* uc.^0.5 .* vt.^1.5));
%r = -Ei ./ Er_g;
%Er = 1 + De1 .* sintheta.^2 - De2 .* (1 - sintheta.^2) - Di1 - Di2;

    aa = De2g .* (De1 + De2);
    bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
    cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

    sintheta2j = (-bb + (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
    sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
    sintheta = (sintheta2jj).^0.5;

    r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
    kp = kc .* (1 - sintheta.^2).^0.5 ./ sintheta;
    
    rz = [rz; r];
    kpz = [kpz; kp];
    sinthetaz = [sinthetaz sintheta];
end

arf = [0 : 0.001 :0.1]';
arfsize = size(arf);
arfhang = arfsize(:,1);

for ii = 1 : arfhang
    kcz = [kcz; kc];
end

pcolor(kcz,kpz,rz)
shading flat

kczll = kcz(:);
kpzll = kpz(:);
rzl = abs(rz(:));
f0 = ((kczll).^2 + (kpzll).^2).^0.5 .* 4000 ./ 2 ./ pi;

pcolor(W0,arf,abs(rz))
shading flat

plot(W0,abs(r));

kc0 = W0 ./ uc;
k0 = kc0 ./ sintheta;
kp0 = k0 .* (1 - sintheta.^2).^0.5;

%哨声波色散
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);
arf = 0.01;
W0 = 2 .* pi .* [50000 : 10 : 90000];
f0 = [50000 : 10 : 90000]';
W1 = 2 .* pi .* [200 : 1 : 400]';
f1 = [200 : 1 : 400]';
k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
kc= W0 ./ uc;

De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;
Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

aa = De2g .* (De1 + De2);
bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
sintheta = (sintheta2jj).^0.5;

r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
kp = kc .* (1 - sintheta.^2).^0.5 ./ sintheta;

kc0 = W0 ./ uc;
k0 = kc0 ./ sintheta;
kp0 = k0 .* (1 - sintheta.^2).^0.5;

W = ((Wpe.^2 .* (kp0 - k1).^2 ./ (kc0.^2 + (kp0 - k1).^2) + (1 - arf) .* Wpi.^2 + arf .* mi ./ mr .* Wpi.^2) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
pcolor(f0,f1,abs(W0 - W - W1));
shading flat

detW = W0 - W - W1;
min(min(detW))

%哨声波色散2
height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
% Ti = READdate(201,13);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
kb = 1.38 .* 10.^(-23);
mii = 16 .* me .* 1837;
E0 = 8.854 .* 10.^(-12);
Wpe = (Ne .* e.^2 ./ (E0 .* me)).^(0.5);
Wpi = Wpe ./ (1837 .* 16).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;

arf = 0.1;
arf0 = 0;
W0 = 2 .* pi .* [300000 : 1000 : 500000];
f0 = [300000 : 1000 : 500000]';
W1 = 2 .* pi .* [20000 : 100 : 30000]';
f1 = [20000 : 100 : 30000]';
k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
kc= W0 ./ uc;

De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;
Wpi = Wpe ./ (1837 .* 16).^0.5;
Di1 = (8./9) .* arf0 .* Wpi.^2 ./ W0.^2 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^2 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^2 + 8 .* arf3 .* Wpi.^2 ./ W0.^2 + 4 .* arf4 .* Wpi.^2 ./ W0.^2 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^2 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
Di1g = 2 .* ((8./9) .* arf0 .* Wpi.^2 ./ W0.^3 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^3 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^3 + 8 .* arf3 .* Wpi.^2 ./ W0.^3 + 4 .* arf4 .* Wpi.^2 ./ W0.^3 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^3 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^3);
Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

aa = De2g .* (De1 + De2);
bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
sintheta = (sintheta2jj).^0.5;

r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
kp = kc .* (1 - sintheta.^2).^0.5 ./ sintheta;

kc0 = W0 ./ uc;
k0 = kc0 ./ sintheta;
kp0 = k0 .* (1 - sintheta.^2).^0.5;

W = ((Wpe.^2 .* (kp0 - k1).^2 ./ (kc0.^2 + (kp0 - k1).^2) + (8./9) .* arf0 .* Wpi.^2 + (arf1 - arf - arf0) .* Wpi.^2 + (8./7) .* arf2 .* Wpi.^2 + 8 .* arf3 .* Wpi.^2 + 4 .* arf4 .* Wpi.^2 + 0.5 .* arf5 .* Wpi.^2 + 8./15 .* arf6 .* Wpi.^2 + arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* vt.^1.5)) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
pcolor(f0,f1,abs(W0 - W - W1));
shading flat

detW = W0 - W - W1;
detf = detW./2./pi;
f0 = f0';
min(min(detW))
max(max(detW))

%r求解2
kc0 = [120 : 0.05 : 130];
kp = [8.68 : 0.00001 :  8.682]';
k0 = ((kc0).^2 + (kp).^2).^0.5;
sintheta = kc0 ./ k0;
W0 = k0 .* sintheta .* uc;
sintheta2 = (sintheta).^2;
E = 1 + Wpe.^2 .* sintheta.^2 ./ (k0.^2 .* c.^2);
y = 1 + Wpe.^2 .* (1 + Wpe.^2 ./ (k0.^2 .* c.^2 .* (1 + beta))) .* sintheta.^2 ./ Wce.^2;
De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
De2g = 2 .* Wpe.^2 .* (1 - sintheta.^2) ./ W0.^3;
Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
yg = -2 .* Wpe.^4 .* sintheta.^4 .* uc.^2 ./ (Wce.^2 .* W0.^3 .* c.^2 .* (1 + beta));
%Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 ./ (4 .* kc.^2 .* uc.^0.5 .* vt.^1.5);
Er_g = yg + De2g + Di1g + Di2g;
Ei = arf .* (mi ./ mr) .* Wpi.^2 ./ (4 .* ((k0 .* sintheta).^2 .* uc.^0.5 .* vt.^1.5));
r = -Ei ./ Er_g;
%Er = y - Wpe.^2 .* (1 - sintheta.^2) ./ (W.^2 .* E) - (1 - arf) .* Wpi.^2 ./ W.^2 - arf .* (mi ./ mr) .*  Wpi.^2 .* W ./ (4 .* (k .* sintheta).^2 .* uc.^0.5 .* vt.^1.5);
Er = 1 + De1 .* sintheta.^2 - De2 .* (1 - (sintheta).^2) - Di1 - Di2;

pcolor(kc0,kp,abs(r));
shading flat

%线源扩散
kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
%Ne = Wpe.^2 .* E0 .* me ./ e.^2;
angle_0 = - atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
t = 60.5;
Nnz1 = [];
%Nnz11 = [];
Nnz2 = [];
Nnz22 = [];
for angle = -pi : pi./ 200 : pi
    for R = 0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3
        fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
        Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .*vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
        Nnz1 = [Nnz1 Nn];
    end
    Nnz22 = Nnz1;
    Nnz2 = [Nnz2;Nnz22];
    Nnz1 = [];
end
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3];
angle = [-pi : pi./ 200 : pi]';
angleshu = angle .* 180 ./ pi;
%h = [R .* sin(angle)]';
pcolor(R,angle,Nnz2);
shading flat
pcolor(R,angle,log10(Nnz2));
shading flat

NH2O = Nnz2 .* 4 ./ 7;
kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);

E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
Ne = Wpe.^2 .* E0 .* me ./ e.^2;

Nr = kCE .* Neh .* NH2O ./ (kDR .* Neh + kCE .* NH2O);
Nr(Nr<1) = 1;

arf = Nr ./ Neh;

%球坐标转直角坐标
angle = [-pi : pi./ 200 : pi]';
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3];
elevation = 0;
[xx,yy,zz] = sph2cart(elevation,angle,R);
pcolor(xx,zz,Nnz2)
shading flat

%LH放大
Ne = Neh(201,:);
Wpe = Wpeh(201,:);
Wpi = Wpih(201,:);
arf1 = arf1h(201,:);
kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
%Ne = Wpe.^2 .* E0 .* me ./ e.^2;
mring = 18 .* me .* 1837;
angle_0 = -atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
Nnz1 = [];
Nnz2 = [];
Nnz22 = [];
angle = 0;

W0 = 2 .* pi .* 30000;
De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;
ven = 9.32 .* 10.^(-12) .* N2 .* (1 - 3.44 .* 10.^(-5) .* Teh) + 1.21 .* 10.^(-10) .* O2 .* (1 + 2.15 .* 10.^(-12) .* Teh .^0.5) .* Teh + 5.49 .* 10.^(-10) .* O .* Teh.^(0.5);
vei = 54 .* Neh ./ Teh.^1.5 ./ 10.^6;
veh = ven + vei;
rLHh = 0.5 .* veh .* (1 - WLH.^2 ./ W0.^2 + WLH.^2 ./ (Wce .* Wci));
rLH = rLHh(201,1);

RLH = 640;
ELH = 1 .* 10.^(-6);
%ELHdB = 20 .* log(ELH ./ 10.^(-6));
ELHR = [ELH];
Nr = zeros(1,6000);
angle = [-pi : pi./ 200 : pi]';
R = [0.1 .* 10.^3 : 0.1 .* 10.^3 : 600 .* 10.^3];
for t = 60.025 : 0.025 : 70
    fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
     NH2O = ND0 .* fi_angle .* (erf((R - (t) .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs) .* 4 ./ 7;
     Nr = Nr + kCE .* arf1 .* Ne .* NH2O(201,:) .* 0.025 - kDR .* Nr .* Ne .* 0.025;
end

for t = 70.025 : 0.025 : 85
    RLH = RLH + 1;
    fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
%     for R = 0.4 .* 10.^3 : 0.4 .* 10.^3 : 1000 .* 10.^3
%             fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
%             Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
%             Nnz1 = [Nnz1 Nn];
%     end
     NH2O = ND0 .* fi_angle .* (erf((R - (t) .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs) .* 4 ./ 7;
%      NH2O = Nnz1 .* 4 ./ 7;
     Nr = Nr + kCE .* arf1 .* Ne .* NH2O(201,:) .* 0.025 - kDR .* Nr .* Ne .* 0.025;
%      Nr = kCE .* Ne .* NH2O ./ (kDR .* Ne + kCE .* NH2O);
            
     arf = Nr(:,RLH) ./ Ne;
     Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
     Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
     Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
     Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
            
     aa = De2g .* (De1 + De2);
     bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
     cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

     sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
     sintheta = (sintheta2jj).^0.5;

     r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);

%      detWLH0 = 1./4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 .* (exp(-r .* 0.2) - 1);
     detWLH0 = 1./4 .*  E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 .* (exp((Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g) - rLH) .* 2 .* 0.025) - exp(-rLH .* 0.05));
     WrS = 0.5 .* mring .* uc.^2 .* Nr(:,RLH) .* 2.4 .* 10.^(-4);
     if WrS >= detWLH0
         ELH = ELH .* exp((Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g) - rLH) .* 0.025);
%          ELH = ELH .* exp(-r .* 0.1);
     else
         ELH = ((1./4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 .* exp(-rLH .* 0.05) + WrS) ./ (1./4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g))).^0.5;
%          ELH = ((1./4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 + WrS) ./ (1 ./ 4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g))).^0.5;
     end
     
     ELHR = [ELHR ELH];
     Nnz1 = [];
end

LHR = [640 .* 0.1 .* 10.^3 : 0.1 .* 10.^3 : 0.1 .* (640 + 600) .* 10.^3]';
ELHRdB = 20 .* log10(ELHR ./ 10.^(-6));
plot(LHR,ELHR);
plot(LHR,ELHRdB);
ELHRdBshu = ELHRdB';
%离子环束
vx = 4 .* 10.^3;
vy = 0;
vz = 1 .* 10.^3;
Wcr = 2 .* pi .* 41.2 .* 16 ./ 18;
vxall = [vx];
vyall = [vy];
Sxall = [0];
Syall = [0];
Szall = [0];

for t = 1 .* 10.^(-5) : 1 .* 10.^(-5) : 3 .* 10.^(-2)
    Sy = (2 .* vy - vx .* Wcr .* 1 .* 10.^(-5)) ./ 2 .* 1 .* 10.^(-5);
    Sx = (2 .* vx + vy .* Wcr .* 1 .* 10.^(-5)) ./ 2 .* 1 .* 10.^(-5);
    Sxall = [Sxall Sx];
    Syall = [Syall Sy];
    vy = vy - vx .* Wcr .* 1 .* 10.^(-5);
    vx = vx + vy .* Wcr .* 1 .* 10.^(-5);
    vxall = [vxall vx];
    vyall = [vyall vy];
end

time = [0 .* 10.^(-5) : 1 .* 10.^(-5) : 3 .* 10.^(-2)];
plot(time,Syall);
plot(Sxall,Syall);
plot(vxall,vyall);

%球转直
kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
%Ne = Wpe.^2 .* E0 .* me ./ e.^2;
mring = 18 .* me .* 1837;
angle_0 = pi ./ 2 - atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
t = 80;
Nnz1 = [];
Nnz2 = [];
Nnz22 = [];
angle = 0;

W0 = 2 .* pi .* 30000;
De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;

RLH = 125;
ELH = 10.^(-6);
ELHR = [ELH];

for R = 0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3
        fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
        Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
        Nnz1 = [Nnz1 Nn];
end
NH2O = Nnz1 .* 4 ./ 7;
Nr = kCE .* Ne .* NH2O ./ (kDR .* Ne + kCE .* NH2O);
Nnz1 = [];
            
arf = Nr(:,RLH) ./ Ne;
Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
            
aa = De2g .* (De1 + De2);
bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
sintheta = (sintheta2jj).^0.5;

r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);

zz1 = zz(1:101,:);
zz2 = zz(102:202,:);
zz3 = zz(302:401,:);
zz4 = zz(202:301,:);
xx1 = xx(1:101,:);
xx2 = xx(102:202,:);
xx3 = xx(302:401,:);
xx4 = xx(202:301,:);
xx1 = flip(flip(xx1),2);
xx3 = flip(flip(xx3),2);
zz1 = flip(flip(zz1),2);
zz3 = flip(flip(zz3),2);
xx_y = [xx1 xx2;xx3 xx4];
zz_y = [zz1 zz2;zz3 zz4];
xx_ys = xx_y(:);
zz_ys = zz_y(:);

NH2O1 = NH2O(1:101,:);
NH2O2 = NH2O(102:202,:);
NH2O3 = NH2O(302:401,:);
NH2O4 = NH2O(202:301,:);
NH2O1 = flip(flip(NH2O1),2);
NH2O3 = flip(flip(NH2O3),2);
NH2O_y = [NH2O1 NH2O2;NH2O3 NH2O4];
%zz2 = flip(zz2,2);
xxxz = [];
for iii = -200 : 200
    zzz = abs(zz_y - 1500 .* iii);
    xxz = [];
    for ii = 1 : 3000
        zzzx = find(zzz(:,ii) == min(min(zzz(:,ii))));
        zzzx = zzzx(1,1);
%         [zzzxx zzzxy] = size(zzzx);
%         if zzzxx > 1
%             zzzx = zzzx(2,1);
%         end
        xxz = [xxz xx_y(zzzx,ii)];
    end
    xxxz = [xxxz;xxz];
    detxxxz = diff(xxxz,1,2);
    dett = detxxxz ./ 4000;
end


ELH2D = [];
Nrzbf = [];
t = 80;
for angle = -pi ./ 2 : pi./ 500 : pi ./ 2
    for R = 0.4 .* 10.^3 : 0.4 .* 10.^3 : 1000 .* 10.^3
        fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
        Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
        Nnz1 = [Nnz1 Nn];
    end
    Nnz22 = Nnz1;
    Nnz2 = [Nnz2;Nnz22];
    Nnz1 = [];
end
    
for hang = 1 : 401
   
    ELH = 10.^(-6);
    ELHR = [ELH];
    
    for lie = 125 : 1500
        t = t + dett(hang,lie);
        
        for angle = -pi ./ 2 : pi./ 500 : pi ./ 2
            for R = 0.4 .* 10.^3 : 0.4 .* 10.^3 : 1000 .* 10.^3
                fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
                Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
                Nnz1 = [Nnz1 Nn];
            end
            Nnz22 = Nnz1;
            Nnz2 = [Nnz2;Nnz22];
            Nnz1 = [];
        end
        NH2O = Nnz2 .* 4 ./ 7;
        Nr = kCE .* Ne .* NH2O ./ (kDR .* Ne + kCE .* NH2O);
        
        zzz = abs(zz - (-201 + hang) .* 1000); 
        for ii = 1 : 2500
            zzzx = find(zzz(:,ii) == min(min(zzz(:,ii))));
            Nrzbf = [Nrzbf Nr(zzzx,ii)];
        end
        
        arf = Nrzbf(:,lie) ./ Ne;
        Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
        Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
        Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
        Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
            
        aa = De2g .* (De1 + De2);
        bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
        cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

        sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
        sintheta = (sintheta2jj).^0.5;

        r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
        
        detWLH0 = 1 ./ 4 .* E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 .* (exp(-r .* 2 .* dett(hang,lie)) - 1);
        WrS = 0.5 .* mring .* uc.^2 .* Nrzbf(:,lie) .* 4.8 .* 10.^(-6);
        if WrS >= detWLH0
            ELH = ELH .* exp(-r .* 0.1);
        else
            ELH = ((E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH.^2 + WrS) ./ (E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g))).^0.5;
        end
        
        ELHR = [ELHR ELH];
        Nrzbf = [];
    end
    ELH2D = [ELH2D;ELHR];
end

%洛伦兹分布
vx = [-10.^4 : 20 : 10.^4];
vy = [-10.^4 : 20 : 10.^4]';
fir = vt ./(2 .* pi.^2 .* uc) ./ (((vx.^2 + vy.^2).^0.5 - uc).^2 + vt.^2);
pcolor(vx,vy,fir)
shading flat

%exp(j(wt-kx))1w求解
t = 80;
sx = [0 : 0.005 : 1000];
R0 = [0.4 .* 10.^3 : 40 : 600 .* 10.^3];
W0 = 2 .* pi .* 30000;
ELH = 10.^(-6) .* real(exp(i.*(W0 .* t - W0 ./ uc .* sx)));
ELHR = [];
De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;

kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
Ne = Wpe.^2 .* E0 .* me ./ e.^2;
mring = 18 .* me .* 1837;
angle_0 = pi ./ 2 - atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
angle = 0;
Nnz1 = [];

for t = 0 : 10.^(-6) : 1
%     for R = 0.4 .* 10.^3 : 0.4 .* 10.^2 : 600 .* 10.^3
%         fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
%         Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
%         Nnz1 = [Nnz1 Nn];
%     end
    
    for sxi = 1 : 200001
%         detR0 = abs(R0 - (-400 .* 10.^3 + 4000 .* (t - 80) + (sxi - 1) .* 40));
%         fangwx = find(detR0 == min(detR0));
%         
%         NH2O = Nnz1 .* 4 ./ 7;
%         Nr = kCE .* Ne .* NH2O ./ (kDR .* Ne + kCE .* NH2O);
%             
%         arf = Nr(:,fangwx) ./ Ne;
%         Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
%         Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
%         Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
%         Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
%             
%         aa = De2g .* (De1 + De2);
%         bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
%         cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;
% 
%         sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
%         sintheta = (sintheta2jj).^0.5;
% 
%         r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
        r = 300;

        detWLH0 = E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH(:,sxi).^2 .* (exp(-r .* 2 .* 10.^(-6)) - 1);
        %WrS = 0.5 .* mring .* uc.^2 .* Nr(:,fangwx) .* 4.8 .* 10.^(-6);
        WrS = 0.5 .* mring .* uc.^2 .* 10.^8 .* 4.8 .* 10.^(-6);
        if WrS >= detWLH0
            ELH(:,sxi) = ELH(:,sxi) .* exp(-r .* 10.^(-6));
        else
            ELH(:,sxi) = ((E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH(:,sxi).^2 + WrS) ./ (E0 .* W0 .* (De2g .* (1 - sintheta.^2) + Di1g + Di2g))).^0.5;
        end
     
        ELHR_result = ELH(:,sxi) .* real(exp(i.*(W0 .* t - W0 ./ uc .* (-400 .* 10.^3 + 4000 .* (t - 80) + (sxi - 1) .* 40))));
        ELHR = [ELHR ELHR_result];
    end
    
    ELH = ELHR;
    ELHR = [];
    Nnz1 = [];
end

sx = [0 + 4000 .* t : 0.005 : 1000 .* 1 + 4000 .* t];
%sx = [-400 .* 10.^3 + 400 .* (t - 80) : 40 : 1000 .* 10.^3 + 400 .* (t - 80)]; 
plot(sx,ELH);

%exp(j(wt-kx))2w求解
t = 64.9;
h = (height - 480) .* 10.^3 .* ones(401,3001);
sx = [-800 .* 10.^3 : 400 : 800 .* 10.^3];
Rx = [0.4 .* 10.^3 : 400 : 600 .* 10.^3];
W0 = 2 .* pi .* 30000;
ELH = 10.^(-6) .* ones(401,3001);
ELHR = [];
De1 = Wpeh.^2 ./ Wce.^2;
De2 = Wpeh.^2 ./ W0.^2;
De2g = 2 .* Wpeh.^2 ./ W0.^3;

kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
%Ne = Wpe.^2 .* E0 .* me ./ e.^2;
mring = 18 .* me .* 1837;
angle_0 = pi ./ 2 - atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
angle = [-pi : pi./ 200 : pi]' .* ones(401,1500);
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3] .* ones(401,1500);
ELH = 10.^(-6) .* ones(401,4001);
 parfor hang = 1 : 401
    Ne = Neh(hang,:);
    Wpe = Wpeh(hang,:);
    Wpi = Wpih(hang,:);
    h = (-201 + hang) .* 1500 .* ones(1,4001);
%     zzz = abs(zz_y - (-201 + hang) .* 1500);
for tt = 0 : 1 : 300
    fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
    
    NH2O = ND0 .* fi_angle .* (erf((R - (65 + 0.1 .* tt) .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (65 + 0.1 .* tt - min(65 + 0.1 .* tt,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs) .* 4 ./ 7;

    sx = [-800 .* 10.^3 + 400 .* (65 + 0.1 .* tt - 65) : 400 : 800 .* 10.^3 + 400 .* (65 + 0.1 .* tt - 65)]; 

    NH2O1 = NH2O(1:101,:);
    NH2O2 = NH2O(102:202,:);
    NH2O3 = NH2O(302:401,:);
    NH2O4 = NH2O(202:301,:);
    NH2O1 = flip(flip(NH2O1),2);
    NH2O3 = flip(flip(NH2O3),2);
    NH2O_y = [NH2O1 NH2O2;NH2O3 NH2O4];

    Nr = kCE .* Ne .* NH2O_y ./ (kDR .* Ne + kCE .* NH2O_y);
    Nr_ys = Nr(:);
    F = scatteredInterpolant(xx_ys,zz_ys,Nr_ys);
    Nrzbf = F(sx,h);

    for sxi = 1 : 4001
            
        arf = Nrzbf(:,sxi) ./ Ne;
        Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
        Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
        Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
        Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
            
        aa = De2g(hang,:) .* (De1(hang,:) + De2(hang,:));
        bb = -(De2g(hang,:) + Di1g + Di2g) .* (De1(hang,:) + De2(hang,:)) + De2g(hang,:) .* (1 - Di1 - Di2 - De2(hang,:));
        cc = -(Di1g + Di2g + De2g(hang,:)) .* (1 - Di1 - Di2 - De2(hang,:)) + Di2 .* Di2g;

        sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
        sintheta = (sintheta2jj).^0.5;

        %r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);

        detWLH0 = 1./4 .*  E0 .* W0 .* (De2g(hang,:) .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH(hang,sxi).^2 .* (exp(Di2 ./ ((1 - sintheta.^2) .* De2g(hang,:) + Di1g + Di2g) .* 2 .* 0.1) - 1);
        WrS = 0.5 .* mring .* uc.^2 .* Nrzbf(:,sxi) .* 4.8 .* 10.^(-6);
%         WrS = 0.5 .* mring .* uc.^2 .* 10.^8 .* 4.8 .* 10.^(-6);
        if WrS >= detWLH0
            ELH(hang,sxi) = ELH(hang,sxi) .* exp(Di2 ./ ((1 - sintheta.^2) .* De2g(hang,:) + Di1g + Di2g) .* 0.1);
        else
            ELH(hang,sxi) = (( 1./4 .* E0 .* W0 .* (De2g(hang,:) .* (1 - sintheta.^2) + Di1g + Di2g) .* ELH(hang,sxi).^2 + WrS) ./ (1./4 .* E0 .* W0 .* (De2g(hang,:) .* (1 - sintheta.^2) + Di1g + Di2g))).^0.5;
        end
       
    end
end
 end

sx = [-800 .* 10.^3 + 400 .* (t - 70) : 400 : 800 .* 10.^3 + 400 .* (t - 70)]; 
pcolor(sx,height, ELH);
shading flat

ELHR2Dtu = 20 .* log10(ELHR2D ./ 10.^(-6));

save ELH30K-70-150.mat ELH
%par
shiyana = ones(10,10);
parfor shiyant = 1 : 10
    %shiyanpart = shiyant;
    shiyantt = shiyant;
    shiyanb = shiyanpart .* ones(1,10)
    shiyana(shiyant,:) = shiyanb;
end

hangju = ones(501,1500,161);
hangjuzz = ones(501,1500,161);

for hang = 1 : 161 
    hangjuzz(:,:,hang) = ones(501,1500) .* zz;
end

for hang = 1 : 161
    hangju(:,:,hang) = (-81 + ones(501,1500) .* hang) .* 1000;
end
Nrzbf = [];
Nrzbfz = [];
for hang = 1 : 161
for ii = 1 : 1500
    zzz = abs(hangjuzz - hangju);
    zzzx = find(zzz(:,ii,hang) == min(min(zzz(:,ii,hang))));
    Nrzbf = [Nrzbf Nn(zzzx,ii)];
end
Nrzbfz = [Nrzbfz;Nrzbf];
Nrzbf = [];
end
%xiankuo2
t = 90;
angle = [-pi ./ 2 : pi./ 500 : pi ./ 2]' .* ones(501,1500);
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3] .* ones(501,1500);
fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
pcolor(R,angle,Nn);
shading flat

%直角坐标系Nr
t = 150;
W0 = 2 .* pi .* 30000;
fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
Nn = ND0 .* fi_angle .* (erf((R - t .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (t - min(t,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs);
    
NH2O = Nn .* 4 ./ 7;
NH2O1 = NH2O(1:251,:);
NH2O2 = NH2O(252:502,:);
NH2O3 = NH2O(752:1001,:);
NH2O4 = NH2O(502:751,:);
NH2O1 = flip(flip(NH2O1),2);
NH2O3 = flip(flip(NH2O3),2);
NH2O_y = [NH2O1 NH2O2;NH2O3 NH2O4];
%Nr = kCE .* Neh .* NH2O_y ./ (kDR .* Neh + kCE .* NH2O_y);
%Nr = kCE .* Neh .* NH2O ./ (kDR .* Neh + kCE .* NH2O);
sx = [-400 .* 10.^3 : 400 : 800 .* 10.^3];
Nrzbf = [];
Nrz = [];
Nr1 = ones(401,3001);
Nr = ones(401,3001);
Nez = ones(401,3001);
parfor hang = 1 : 401
    Ne = Neh .* ones(1,3001);
    Wpe = (Ne .* e.^2 ./ (E0 .* me)).^(0.5);
    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    Wpe = Wpeh(hang,:);
    Wpi = Wpih(hang,:);
    arf = 0;
    arf0 = 0;
    arf1 = arf1h .* ones(1,3001);
    arf2 = arf2h;
    arf3 = arf3h;
    arf4 = arf4h;
    arf5 = arf5h;
    arf6 = arf6h;
    Te = Teh;
    Ti = Tih;
    rLH = rLHh;
    Nr1 = ones(401,3001);
    
    h = [-200 : 200]' .* 1500 .* ones(1,3001);
    v2z = -1000 .* ones(401,3001);
    [Negx,Negz] = gradient(Ne);
    [NOpgx,NOpgz] = gradient(Ne .* arf1);
    v1z = real((-2 .* (kb .* Ti ./ mii .* NOpgz ./ (Ne .* arf1) + kb .* Te ./ me .* Negz ./ Ne)).^0.5 ./500 .* ones(1,3001));
    for tt = 1 : 400
    fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));
    
    NH2O = ND0 .* fi_angle .* (erf((R - (60 + 0.1 .* tt) .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (60 + 0.1 .* tt - min(60 + 0.1 .* tt,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs) .* 4 ./ 7;

    sx = [-600 .* 10.^3 + 4000 .* (65 + 0.1 .* tt - 65) : 400 : 600 .* 10.^3 + 4000 .* (65 + 0.1 .* tt - 65)] .* ones(401,1); 
    NH2O_y = NH2O(:);
    F = scatteredInterpolant(xx_y,zz_y,NH2O_y);
    NH2Obf = F(sx,h);
    [v1zgx,v1zgz] = gradient(v1z.^2);
    [v2zgx,v2zgz] = gradient(v2z.^2);
    [Negx,Negz] = gradient(Ne);
    [NOpgx,NOpgz] = gradient(Ne .* arf1);
    [Nrgx,Nrgz] = gradient(Nr1);
    
    v1z = v1z + 0.1 .* ((-0.5 .* v1zgz - kb .* Ti ./ mii .* NOpgz ./ (Ne .* arf1) ./ 250000 - kb .* Te ./ me .* Negz ./ Ne ./ 250000) ./ 1500 - 9.7 .* 10.^(-14) .* Nr1 .* (v1z - v2z));
    
    v2z = v2z + 0.1 .* ((-0.5 .* v2zgz - 100.^2 .* Nrgz ./ Nr1 ./ 250000 - kb .* Te ./ me .* Negz ./ Ne ./ 250000) ./ 1500 - 9.7 .* 10.^(-14) .* (Ne .* arf1) .* (v2z - v1z));

    Nrmax = kCE .* arf1 .* Ne .* NH2Obf ./ (kDR .* Ne + kCE .* NH2Obf);
    [av1zgx,av1zgz] = gradient(arf1 .* v1z);
    [Nrv21zgx,Nrv21zgz] = gradient(Nr1 .* v2z);
    
    detNr1 = kCE .* arf1 .* Ne .* NH2Obf .* 0.1 - kDR .* Nr1 .* Ne .* 0.1 - Nrv21zgz ./ 1500 .* 0.1;
   
    detNe = -kDR .* (Nr1 + Nr2) .* Ne .* 0.1;
    detNr1(isnan(detNr1)) = 0;
    
    detNe(isnan(detNe)) = 0;
    
    Nr1 = [Nr1(:,2:3001) ones(401,1)] + detNr1;
    
    Nr1(isnan(Nr1)) = 1;
    Nr1(Nr1<1) = 1;
    
    Ne = [Ne(:,2:3001) Neh] + detNe;
    Ne(isnan(Ne)) = Neh(hang,:);
    
    Wpe = (Ne .* e.^2 ./ (E0 .* me)).^(0.5);
    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    end
    Nr(hang,:) = Nr1(hang,:);
    Nez(hang,:) = Ne(hang,:);
end

h = [-200 : 200]' .* 1500 .* ones(401,3001);
sx = [-600 .* 10.^3 + 4000 .* (70 - 60) : 400 : 600 .* 10.^3 + 4000 .* (70 - 60)] .* ones(401,3001); 
pcolor(sx,h,Nr)
shading flat

save Nr-60-100-fuhe-shuyun-480km-new.mat Nr
save Nez-60-100-fuhe-shuyun-480km-new.mat Nez

max(max(real(abs(Nr))))

% zzzz = 10.^3 .* [-300 : 1.5 :300]' .* ones(401,5000);
% pcolor(xxxz,zzzz,abs(r))
% shading flat

% arf = Nr ./ Nez;
% Wpe = (Nez .* e.^2 ./ (E0 .* me)).^(0.5);
% Wpi = Wpe ./ (1837 .* 16).^0.5;
% De1 = Wpe.^2 ./ Wce.^2;
% De2 = Wpe.^2 ./ W0.^2;
% Di1 = (8./9) .* arf0 .* Wpi.^2 ./ W0.^2 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^2 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^2 + 8 .* arf3 .* Wpi.^2 ./ W0.^2 + 4 .* arf4 .* Wpi.^2 ./ W0.^2 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^2 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^2;
% Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
% Di1g = 2 .* ((8./9) .* arf0 .* Wpi.^2 ./ W0.^3 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^3 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^3 + 8 .* arf3 .* Wpi.^2 ./ W0.^3 + 4 .* arf4 .* Wpi.^2 ./ W0.^3 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^3 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^3);
% Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);
% De2g = 2 .* Wpe.^2 ./ W0.^3;
% 
% 
% aa = De2g .* (De1 + De2);
% bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
% cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;
% 
% sintheta2j = (-bb + (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
% sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
% sintheta = (sintheta2jj).^0.5;
% 
% r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
% pcolor(sx,h,real(abs(r)))
% shading flat
% 
% max(max(real(abs(r))))

xo = xxxz(:);
zo=zzzz(:) + 480 .* 10.^3;
r= abs(r);
ro = r(:);

%Ne-Nr-r
W0 = 2 .* pi .* 3 .* 10.^4;
Ne = [3.*10.^10 : 10.^8 : 1.5.*10.^11];
Nr = [10.^7 : 10.^5 : 1.5.*10.^7]';
arf = Nr ./ Ne;
arf = [0.001 : 0.00001 : 0.0015]';
Wpe = (Ne .* e.^2 ./ (E0 .* me)).^(0.5);
De1 = Wpe.^2 ./ Wce.^2;
De2 = Wpe.^2 ./ W0.^2;
De2g = 2 .* Wpe.^2 ./ W0.^3;
Wpi = Wpe ./ (1837 .* 16).^0.5;
Di1 = (1 - arf) .* Wpi.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
Di1g = 2 .* (1 - arf) .* Wpi.^2 ./ W0.^3;
Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

aa = De2g .* (De1 + De2);
bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
sintheta = (sintheta2jj).^0.5;

r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);

% pcolor(Ne,Nr,abs(r))
% shading flat

pcolor(Ne,arf,abs(r))
shading flat

%扩散zj-angle
angle = [-pi : pi./ 200 : pi]' - atan(1 ./ 4);
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3];
elevation = 0;
[xx,yy,zz] = sph2cart(elevation,angle,R);

xx_y = xx(:);
zz_y = zz(:);

angle = [-pi : pi./ 200 : pi]' .* ones(401,1500);
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3] .* ones(401,1500);

fi_angle = (erf((angle + angle_0) ./ detangle) - erf((angle - angle_0) ./ detangle)) ./ (exp(-detangle.^2 ./ 4) .* cos(angle_0) - erf(angle_0 ./ detangle));   
NH2O = ND0 .* fi_angle .* (erf((R - (150) .* vs) .* vs ./ ((2).^0.5 .* R .* vm)) - erf((R - (150 - min(150,te)) .* vs) .* vs ./ ((2).^0.5 .* R .*vm))) ./ (8 .* pi .* R.^2 .* vs) .* 4 ./ 7;
sx = [-400 .* 10.^3 : 1000 : 600 .* 10.^3] .* ones(1001,1); 
h = [-480.*10.^3 : 1000 : 520.*10.^3]' .* ones(1,1001);
NH2O_y = NH2O(:);
F = scatteredInterpolant(xx_y,zz_y,NH2O_y);
NH2Obf = F(sx,h);
NH2Obf(NH2Obf<1) = 1;
pcolor(sx,h,log10(NH2Obf));
shading flat

pcolor(R,angle,NH2O);
shading flat
pcolor(xx,zz,log(NH2O));
shading flat

%ion分布cz
xx = [-160 : 0.4 : 240] .* ones(201,1001);
zz = [330 : 1.5 : 630]' .* ones(201,1001);
xx_y = xx(:);
zz_y = zz(:);
Nrz = Nrz1(:) + Nrz2(:);
F = scatteredInterpolant(xx_y,zz_y,Nrz);
h = [330 : 1 : 630]' .* ones(1,1001);
sx = [0 : 0.4 : 400] .* ones(301,1);
hh = [330 : 1 : 630]';
sxsx = [0 : 0.4 : 400];
Nr = F(sx,h);
Nr(Nr<1) = 1;
pcolor(sxsx,hh,log10(Nr));
shading flat

%ion分布
height = READdate(:,1);
Neh = READdate(:,2);
arf1h = READdate(:,3);
arf2h = READdate(:,4);
arf3h = READdate(:,5);
arf4h = READdate(:,6);
arf5h = READdate(:,7);
arf6h = READdate(:,8);
Teh = READdate(:,9);
O = READdate(:,10);
N2 = READdate(:,11);
O2 = READdate(:,12);
Tih = READdate(:,13);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
kb = 1.38 .* 10.^(-23);
mii = 16 .* me .* 1837;
E0 = 8.854 .* 10.^(-12);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 95000;
beta = 4.2 .* 10.^(-6);
c = 3 .* 10.^8;
uc = 4 .* 10.^3;
vt = 0.1 .* 10.^3;
mi = 16;
mr = 18;
WLH = (Wpih.^2 .* Wce.^2 ./ (Wpeh.^2 + Wce.^2)).^0.5;
ven = 9.32 .* 10.^(-12) .* N2 .* (1 - 3.44 .* 10.^(-5) .* Teh) + 1.21 .* 10.^(-10) .* O2 .* (1 + 2.15 .* 10.^(-12) .* Teh .^0.5) .* Teh + 5.49 .* 10.^(-10) .* O .* Teh.^(0.5);
vei = 54 .* Neh ./ Teh.^1.5 ./ 10.^6;
veh = ven + vei;
rLHh = 0.5 .* veh .* (1 - WLH.^2 ./ W0.^2 + WLH.^2 ./ (Wce .* Wci));

t = 59.9;

kCE = 3.2 .* 10.^(-15);
kDR = 3.6 .* 10.^(-13);
E0 = 8.854 .* 10.^(-12);
e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
mring = 18 .* me .* 1837;
angle_0 = - atan(1 ./ 4);
detangle = pi ./ 6;
vs = 3.2 .* 10.^3;
vm = 0.1 .* 10.^3;
ND0 = 3.94 .* 10.^24;
te = 60;
angle = [-pi : pi./ 200 : pi]' - atan(1 ./ 4);%角度只用改这
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3];
elevation = 0;
[xx,yy,zz] = sph2cart(elevation,angle,R);
angle = [-pi : pi./ 200 : pi]' .* ones(401,1500);
R = [0.4 .* 10.^3 : 0.4 .* 10.^3 : 600 .* 10.^3] .* ones(401,1500);