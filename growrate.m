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
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 94340;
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

height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;

Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
Ti = READdate(201,13);
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);

ELH = 1 .* 10.^(-1);
ELH_DB = 20 .* log10(ELH./10.^(-6));
% W0 = 94340;
% k1 = (W1 .* Wpe.^2 ./ (Wce - W1) ./ c.^2).^0.5;
arf = 0.001;
arf0 = 0;
W0 = 2 .* pi .* [80000 : 10 : 110000];
f0 = [80000 : 10 : 110000];
% W1 = 2 .* pi .* [20000 : 10 : 30000]';
% f1 = [20000 : 10 : 30000]';
W0_plot = [];
k0x_plot = [];
k0z_plot = [];
W_plot = [];
kx_plot = [];
kz_plot = [];

for f1 = 200 : 1 : 400
    Wpi = Wpih(201,1);
    W1 = 2 .* pi .* f1;
    k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
    k0x = W0 ./ uc;

    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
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
    
    k0x = W0 ./ uc;
    k0 = k0x ./ sintheta;
    k0z = k0 .* (1 - sintheta.^2).^0.5;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    W = ((Wpe.^2 .* (k0z - k1).^2 ./ (k0x.^2 + (k0z - k1).^2) + (8./9) .* arf0 .* Wpi.^2 + (arf1 - arf - arf0) .* Wpi.^2 + (8./7) .* arf2 .* Wpi.^2 + 8 .* arf3 .* Wpi.^2 + 4 .* arf4 .* Wpi.^2 + 0.5 .* arf5 .* Wpi.^2 + 8./15 .* arf6 .* Wpi.^2 + arf .* (mi ./ mr) .* Wpi.^2) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
    kz = k0z - k1;
    kx = k0x;
    detW = W0 - W - W1;
    detWabs = abs(detW);
    fangwx = find(detWabs == min(detWabs));
    W0_plot = [W0_plot W0(:,fangwx)];
    k0x_plot = [k0x_plot k0x(:,fangwx)];
    k0z_plot = [k0z_plot k0z(:,fangwx)];
    kx_plot = [kx_plot kx(:,fangwx)];
    kz_plot = [kz_plot kz(:,fangwx)];
    W_plot = [W_plot W(:,fangwx)];

end

Wpi = Wpih(201,1);
W1 = 2 .* pi .* [200 : 1 : 400];
f1 = [200 : 1 : 400];
plot(W1./2./pi,W0_plot./2./pi);
f11= (W1./2./pi)';
f00 = (W0_plot./2./pi)';

W0 = W0_plot;
k0x = k0x_plot;
k0z = k0z_plot;
kx = kx_plot;
kz = kz_plot;
W = W_plot;
k = (kx.^2 + kz.^2).^0.5;
k0 = (k0x.^2 + k0z.^2).^0.5;

k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
fi_LHWave = ELH ./ k0;

D1_whistler = W1.^2 + W1 .* Wpe.^2 ./ Wce - k1.^2 .* c.^2;
D1_whistler_g = 2 .* W1 + Wpe.^2 ./ Wce;
epsilon_LH = 1 + Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W.^2 .* kz.^2 ./ k.^2 - Wpi.^2 ./ W.^2;
epsilon_LH_g = 2 .* Wpe.^2 ./ W.^3 .* kz.^2 ./ k.^2 + 2 .* Wpi.^2 ./ W.^3;
arf11 = Wpe.^2 .* e ./ (2 .* me .* W .* k.^2) .* ((k0x.^2 ./ Wce.^2 - k0z .* k1 ./ (W1 .* W0)) .* kx ./ Wce + ...
    (k0x .* k0z ./ (W0 .* Wce) - k1 .* k0x ./ (W1 .* Wce)));
arf22 = -(Wpe.^2 .* e ./ (2 .* me .* W .* k.^2)) .* (k0z .* k1 .* kx .* W ./ (Wce.^2 .* W1 .* W0));
arfxx = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (W0 .* (1 - Wpi.^2 ./ W.^2) + W .* (1 - Wpi.^2 ./ W0.^2));
arfyy = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (Wce .* (1 - Wpi.^2 ./ W0.^2) - Wce .* (1 - Wpi.^2 ./ W.^2));
whistler_growth = (((arf11 .* arfyy + arf22 .* arfxx).^2 .* fi_LHWave.^4 ./ (D1_whistler_g .* epsilon_LH_g).^2).^0.25)';


%25.2kHz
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
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;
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

height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;

Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
Ti = READdate(201,13);
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);

ELH = 10 .* 10.^(-1);
% W0 = 94340;
k1 = (W1 .* Wpe.^2 ./ (Wce - W1) ./ c.^2).^0.5;
arf = 0.01;
arf0 = 0;
W0 = 2 .* pi .* [420000 : 10 : 430000];
% f0 = [70000 : 100 : 110000];
% W1 = 2 .* pi .* [20000 : 10 : 30000]';
% f1 = [20000 : 10 : 30000]';
W0_plot = [];
k0x_plot = [];
k0z_plot = [];
W_plot = [];
kx_plot = [];
kz_plot = [];

for f1 = 25000 : 1 : 25400
    Wpi = Wpih(201,1);
    W1 = 2 .* pi .* f1;
    k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
    k0x = W0 ./ uc;

    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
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
    
    k0x = W0 ./ uc;
    k0 = k0x ./ sintheta;
    k0z = k0 .* (1 - sintheta.^2).^0.5;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    W = ((Wpe.^2 .* (k0z - k1).^2 ./ (k0x.^2 + (k0z - k1).^2) + (8./9) .* arf0 .* Wpi.^2 + (arf1 - arf - arf0) .* Wpi.^2 + (8./7) .* arf2 .* Wpi.^2 + 8 .* arf3 .* Wpi.^2 + 4 .* arf4 .* Wpi.^2 + 0.5 .* arf5 .* Wpi.^2 + 8./15 .* arf6 .* Wpi.^2 + arf .* (mi ./ mr) .* Wpi.^2) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
    kz = k0z - k1;
    kx = k0x;
    detW = W0 - W - W1;
    detWabs = abs(detW);
    fangwx = find(detWabs == min(detWabs));
    W0_plot = [W0_plot W0(:,fangwx)];
    k0x_plot = [k0x_plot k0x(:,fangwx)];
    k0z_plot = [k0z_plot k0z(:,fangwx)];
    kx_plot = [kx_plot kx(:,fangwx)];
    kz_plot = [kz_plot kz(:,fangwx)];
    W_plot = [W_plot W(:,fangwx)];

end

Wpi = Wpih(201,1);
W1 = 2 .* pi .* [25000 : 1 : 25400];
f1 = [200 : 1 : 400];
plot(W1./2./pi,W0_plot./2./pi);
f11= (W1./2./pi)';
f00 = (W0_plot./2./pi)';

W0 = W0_plot;
k0x = k0x_plot;
k0z = k0z_plot;
kx = kx_plot;
kz = kz_plot;
W = W_plot;
k = (kx.^2 + kz.^2).^0.5;
k0 = (k0x.^2 + k0z.^2).^0.5;

k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
fi_LHWave = ELH ./ k0;

D1_whistler = W1.^2 + W1 .* Wpe.^2 ./ Wce - k1.^2 .* c.^2;
D1_whistler_g = 2 .* W1 + Wpe.^2 ./ Wce;
epsilon_LH = 1 + Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W.^2 .* kz.^2 ./ k.^2 - Wpi.^2 ./ W.^2;
epsilon_LH_g = 2 .* Wpe.^2 ./ W.^3 .* kz.^2 ./ k.^2 + 2 .* Wpi.^2 ./ W.^3;
arf_grow = Wpe.^2 .* e ./ (2 .* me .* W .* k.^2) .* ((k0x.^2 ./ Wce.^2 - k0z .* k1 ./ (W1 .* W0)) .* kx ./ Wce + (-k1 .* k0x ./ (W1 .* Wce) + k0x .* k0z ./ (W0 .* Wce)) .* kz ./ W - k0z .* k1 .* kx .* W ./ (Wce.^2 .* W0 .* W1));
arf1_grow_c = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (W0 .* (1 - Wpi.^2 ./ W.^2) + W .* (1 - Wpi.^2 ./ W0.^2));
arf11 = Wpe.^2 .* e ./ (2 .* me .* W .* k.^2) .* ((k0x.^2 ./ Wce.^2 - k0z .* k1 ./ (W1 .* W0)) .* kx ./ Wce + ...
    (k0x .* k0z ./ (W0 .* Wce) - k1 .* k0x ./ (W1 .* Wce)));
arf22 = -(Wpe.^2 .* e ./ (2 .* me .* W .* k.^2)) .* (k0z .* k1 .* kx .* W ./ (Wce.^2 .* W1 .* W0));
arfxx = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (W0 .* (1 - Wpi.^2 ./ W.^2) + W .* (1 - Wpi.^2 ./ W0.^2));
arfyy = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (Wce .* (1 - Wpi.^2 ./ W0.^2) - Wce .* (1 - Wpi.^2 ./ W.^2));
whistler_growth = (((arf11 .* arfyy + arf22 .* arfxx).^2 .* fi_LHWave.^4 ./ (D1_whistler_g .* epsilon_LH_g).^2).^0.25)';


%r-E-Ne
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
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 94340;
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

height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;

Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
Ti = READdate(201,13);
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);

ELH = 1 .* 10.^(-1);
ELH_DB = 20 .* log10(ELH./10.^(-6));
% W0 = 94340;
% k1 = (W1 .* Wpe.^2 ./ (Wce - W1) ./ c.^2).^0.5;
arf = 0.001;
arf0 = 0;
W0 = 2 .* pi .* [80000 : 10 : 110000];
f0 = [80000 : 10 : 110000];
% W1 = 2 .* pi .* [20000 : 10 : 30000]';
% f1 = [20000 : 10 : 30000]';
W0_plot = [];
k0x_plot = [];
k0z_plot = [];
W_plot = [];
kx_plot = [];
kz_plot = [];

rr = [];
rrz = [];

for ee = 0 : 1 : 200
    ELH = 2 .* 10.^(-3) + ee.*5 .* 10.^(-6);
    
for f1 = 200 : 1 : 400
    Wpi = Wpih(201,1);
    W1 = 2 .* pi .* f1;
    k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
    k0x = W0 ./ uc;

    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
    Di1 = (8./9) .* arf0 .* Wpi.^2 ./ W0.^2 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^2 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^2 + 8 .* arf3 .* Wpi.^2 ./ W0.^2 + 4 .* arf4 .* Wpi.^2 ./ W0.^2 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^2 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^2;
    Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
    Di1g = 2 .* ((8./9) .* arf0 .* Wpi.^2 ./ W0.^3 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^3 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^3 + 8 .* arf3 .* Wpi.^2 ./ W0.^3 + 4 .* arf4 .* Wpi.^2 ./ W0.^3 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^3 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^3);
    Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

    aa = De2g .* (De1 + De2);
    bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
    cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

    sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
    sintheta = (sintheta2jj).^0.5;

%     r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
    
    k0x = W0 ./ uc;
    k0 = k0x ./ sintheta;
    k0z = k0 .* (1 - sintheta.^2).^0.5;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    W = ((Wpe.^2 .* (k0z - k1).^2 ./ (k0x.^2 + (k0z - k1).^2) + (8./9) .* arf0 .* Wpi.^2 + (arf1 - arf - arf0) .* Wpi.^2 + (8./7) .* arf2 .* Wpi.^2 + 8 .* arf3 .* Wpi.^2 + 4 .* arf4 .* Wpi.^2 + 0.5 .* arf5 .* Wpi.^2 + 8./15 .* arf6 .* Wpi.^2 + arf .* (mi ./ mr) .* Wpi.^2) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
    kz = k0z - k1;
    kx = k0x;
    k = (kx.^2 + kz.^2).^0.5;
    detW = W0 - W - W1;
    detWabs = abs(detW);
    fangwx = find(detWabs == min(detWabs));
    W0_plot = W0(:,fangwx);
    fi_LHWave = ELH ./ k0(:,fangwx);
    D1_whistler = W1.^2 + W1 .* Wpe.^2 ./ Wce - k1.^2 .* c.^2;
    D1_whistler_g = 2 .* W1 + Wpe.^2 ./ Wce;
    epsilon_LH = 1 + Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W(:,fangwx).^2 .* kz(:,fangwx).^2 ./ k(:,fangwx).^2 - Wpi.^2 ./ W(:,fangwx).^2;
    epsilon_LH_g = 2 .* Wpe.^2 ./ W(:,fangwx).^3 .* kz(:,fangwx).^2 ./ k(:,fangwx).^2 + 2 .* Wpi.^2 ./ W(:,fangwx).^3;
    arf11 = Wpe.^2 .* e ./ (2 .* me .* W(:,fangwx) .* k(:,fangwx).^2) .* ((k0x(:,fangwx).^2 ./ Wce.^2 - k0z(:,fangwx) .* k1 ./ (W1 .* W0_plot)) .* kx(:,fangwx) ./ Wce + ...
        (k0x(:,fangwx) .* k0z(:,fangwx) ./ (W0_plot .* Wce) - k1 .* k0x(:,fangwx) ./ (W1 .* Wce)));
    arf22 = -(Wpe.^2 .* e ./ (2 .* me .* W(:,fangwx) .* k(:,fangwx).^2)) .* (k0z(:,fangwx) .* k1 .* kx(:,fangwx) .* W(:,fangwx) ./ (Wce.^2 .* W1 .* W0_plot));
    arfxx = W1 .* e .* k0(:,fangwx).^3 ./ (2 .* me .* Wce.^2) .* (W0_plot .* (1 - Wpi.^2 ./ W(:,fangwx).^2) + W(:,fangwx) .* (1 - Wpi.^2 ./ W0_plot.^2));
    arfyy = W1 .* e .* k0(:,fangwx).^3 ./ (2 .* me .* Wce.^2) .* (Wce .* (1 - Wpi.^2 ./ W0_plot.^2) - Wce .* (1 - Wpi.^2 ./ W(:,fangwx).^2));
    whistler_growth = (((arf11 .* arfyy + arf22 .* arfxx).^2 .* fi_LHWave.^4 ./ (D1_whistler_g .* epsilon_LH_g).^2).^0.25)';
    rr = [rr whistler_growth];

end
    rrz = [rrz; rr];
    rr = [];
end
EEE = 2 .* 10.^(-3) + [0:1:200]'.*5 .* 10.^(-6);
f1 = [200 : 1 : 400];
pcolor(f1,EEE,rrz)
shading flat

Wpi = Wpih(201,1);
W1 = 2 .* pi .* [200 : 1 : 400];
f1 = [200 : 1 : 400];
plot(W1./2./pi,W0_plot./2./pi);
f11= (W1./2./pi)';
f00 = (W0_plot./2./pi)';

W0 = W0_plot;
k0x = k0x_plot;
k0z = k0z_plot;
kx = kx_plot;
kz = kz_plot;
W = W_plot;
k = (kx.^2 + kz.^2).^0.5;
k0 = (k0x.^2 + k0z.^2).^0.5;

k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
fi_LHWave = ELH ./ k0;

D1_whistler = W1.^2 + W1 .* Wpe.^2 ./ Wce - k1.^2 .* c.^2;
D1_whistler_g = 2 .* W1 + Wpe.^2 ./ Wce;
epsilon_LH = 1 + Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W.^2 .* kz.^2 ./ k.^2 - Wpi.^2 ./ W.^2;
epsilon_LH_g = 2 .* Wpe.^2 ./ W.^3 .* kz.^2 ./ k.^2 + 2 .* Wpi.^2 ./ W.^3;
arf11 = Wpe.^2 .* e ./ (2 .* me .* W .* k.^2) .* ((k0x.^2 ./ Wce.^2 - k0z .* k1 ./ (W1 .* W0)) .* kx ./ Wce + ...
    (k0x .* k0z ./ (W0 .* Wce) - k1 .* k0x ./ (W1 .* Wce)));
arf22 = -(Wpe.^2 .* e ./ (2 .* me .* W .* k.^2)) .* (k0z .* k1 .* kx .* W ./ (Wce.^2 .* W1 .* W0));
arfxx = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (W0 .* (1 - Wpi.^2 ./ W.^2) + W .* (1 - Wpi.^2 ./ W0.^2));
arfyy = W1 .* e .* k0.^3 ./ (2 .* me .* Wce.^2) .* (Wce .* (1 - Wpi.^2 ./ W0.^2) - Wce .* (1 - Wpi.^2 ./ W.^2));
whistler_growth = (((arf11 .* arfyy + arf22 .* arfxx).^2 .* fi_LHWave.^4 ./ (D1_whistler_g .* epsilon_LH_g).^2).^0.25)';


%25.2kHz r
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
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 94340;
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

height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;

Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
Ti = READdate(201,13);
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);

ELH = 1 .* 10.^(-1);
ELH_DB = 20 .* log10(ELH./10.^(-6));
% W0 = 94340;
% k1 = (W1 .* Wpe.^2 ./ (Wce - W1) ./ c.^2).^0.5;
arf = 0.001;
arf0 = 0;
W0 = 2 .* pi .* [400000 : 10 : 450000];
f0 = [400000 : 10 : 450000];
% W1 = 2 .* pi .* [20000 : 10 : 30000]';
% f1 = [20000 : 10 : 30000]';
W0_plot = [];
k0x_plot = [];
k0z_plot = [];
W_plot = [];
kx_plot = [];
kz_plot = [];

rr = [];
rrz = [];

for ee = 0 : 1 : 200
    ELH = 2 .* 10.^(-3) + ee.*5 .* 10.^(-6);
    
for f1 = 21200 : 10 : 29400
    Wpi = Wpih(201,1);
    W1 = 2 .* pi .* f1;
    k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
    k0x = W0 ./ uc;

    De1 = Wpe.^2 ./ Wce.^2;
    De2 = Wpe.^2 ./ W0.^2;
    De2g = 2 .* Wpe.^2 ./ W0.^3;
    Di1 = (8./9) .* arf0 .* Wpi.^2 ./ W0.^2 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^2 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^2 + 8 .* arf3 .* Wpi.^2 ./ W0.^2 + 4 .* arf4 .* Wpi.^2 ./ W0.^2 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^2 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^2;
    Di2 = arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
    Di1g = 2 .* ((8./9) .* arf0 .* Wpi.^2 ./ W0.^3 + (arf1 - arf - arf0) .* Wpi.^2 ./ W0.^3 + (8./7) .* arf2 .* Wpi.^2 ./ W0.^3 + 8 .* arf3 .* Wpi.^2 ./ W0.^3 + 4 .* arf4 .* Wpi.^2 ./ W0.^3 + 0.5 .* arf5 .* Wpi.^2 ./ W0.^3 + 8./15 .* arf6 .* Wpi.^2 ./ W0.^3);
    Di2g = 2 .* arf .* (mi ./ mr) .* Wpi.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

    aa = De2g .* (De1 + De2);
    bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
    cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

    sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
    sintheta = (sintheta2jj).^0.5;

%     r = -Di2 ./ ((1 - sintheta.^2) .* De2g + Di1g + Di2g);
    
    k0x = W0 ./ uc;
    k0 = k0x ./ sintheta;
    k0z = k0 .* (1 - sintheta.^2).^0.5;
    Wpi = Wpe ./ (1837 .* 16).^0.5;
    W = ((Wpe.^2 .* (k0z - k1).^2 ./ (k0x.^2 + (k0z - k1).^2) + (8./9) .* arf0 .* Wpi.^2 + (arf1 - arf - arf0) .* Wpi.^2 + (8./7) .* arf2 .* Wpi.^2 + 8 .* arf3 .* Wpi.^2 + 4 .* arf4 .* Wpi.^2 + 0.5 .* arf5 .* Wpi.^2 + 8./15 .* arf6 .* Wpi.^2 + arf .* (mi ./ mr) .* Wpi.^2) ./ (1 + Wpe.^2 ./ Wce.^2)).^0.5;
    kz = k0z - k1;
    kx = k0x;
    k = (kx.^2 + kz.^2).^0.5;
    detW = W0 - W - W1;
    detWabs = abs(detW);
    fangwx = find(detWabs == min(detWabs));
    W0_plot = W0(:,fangwx);
    fi_LHWave = ELH ./ k0(:,fangwx);
    D1_whistler = W1.^2 + W1 .* Wpe.^2 ./ Wce - k1.^2 .* c.^2;
    D1_whistler_g = 2 .* W1 + Wpe.^2 ./ Wce;
    epsilon_LH = 1 + Wpe.^2 ./ Wce.^2 - Wpe.^2 ./ W(:,fangwx).^2 .* kz(:,fangwx).^2 ./ k(:,fangwx).^2 - Wpi.^2 ./ W(:,fangwx).^2;
    epsilon_LH_g = 2 .* Wpe.^2 ./ W(:,fangwx).^3 .* kz(:,fangwx).^2 ./ k(:,fangwx).^2 + 2 .* Wpi.^2 ./ W(:,fangwx).^3;
    arf11 = Wpe.^2 .* e ./ (2 .* me .* W(:,fangwx) .* k(:,fangwx).^2) .* ((k0x(:,fangwx).^2 ./ Wce.^2 - k0z(:,fangwx) .* k1 ./ (W1 .* W0_plot)) .* kx(:,fangwx) ./ Wce + ...
        (k0x(:,fangwx) .* k0z(:,fangwx) ./ (W0_plot .* Wce) - k1 .* k0x(:,fangwx) ./ (W1 .* Wce)));
    arf22 = -(Wpe.^2 .* e ./ (2 .* me .* W(:,fangwx) .* k(:,fangwx).^2)) .* (k0z(:,fangwx) .* k1 .* kx(:,fangwx) .* W(:,fangwx) ./ (Wce.^2 .* W1 .* W0_plot));
    arfxx = W1 .* e .* k0(:,fangwx).^3 ./ (2 .* me .* Wce.^2) .* (W0_plot .* (1 - Wpi.^2 ./ W(:,fangwx).^2) + W(:,fangwx) .* (1 - Wpi.^2 ./ W0_plot.^2));
    arfyy = W1 .* e .* k0(:,fangwx).^3 ./ (2 .* me .* Wce.^2) .* (Wce .* (1 - Wpi.^2 ./ W0_plot.^2) - Wce .* (1 - Wpi.^2 ./ W(:,fangwx).^2));
    whistler_growth = (((arf11 .* arfyy + arf22 .* arfxx).^2 .* fi_LHWave.^4 ./ (D1_whistler_g .* epsilon_LH_g).^2).^0.25)';
    rr = [rr whistler_growth];

end
    rrz = [rrz; rr];
    rr = [];
end
EEE = 2 .* 10.^(-3) + [0:1:200]'.*5 .* 10.^(-6);
f1 = [21200 : 10 : 29400];
pcolor(f1,EEE,rrz)
shading flat

%group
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
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 94340;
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

height = READdate(201,1);
Ne = READdate(201,2);
arf1 = READdate(201,3);
arf2 = READdate(201,4);
arf3 = READdate(201,5);
arf4 = READdate(201,6);
arf5 = READdate(201,7);
arf6 = READdate(201,8);
% Wpih = (arf1 .* Wpih.^2 + (8./7) .* arf2 .* Wpih.^2 + 8 .* arf3 .* Wpih.^2 + 4 .* arf4 .* Wpih.^2 + 0.5 .* arf5 .* Wpih.^2 + 8./15 .* arf6 .* Wpih.^2).^0.5;

Te = READdate(201,9);
O = READdate(201,10);
N2 = READdate(201,11);
O2 = READdate(201,12);
Ti = READdate(201,13);
Wpe = Wpeh(201,1);
Wpi = Wpih(201,1);

W1 = 2 .* pi .* 25200;
k1 = (W1 .* Wpe.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
whistler_group = 2 .* k1 .* c.^2 ./ (2 .* W1 + Wpe.^2 ./ Wce);
