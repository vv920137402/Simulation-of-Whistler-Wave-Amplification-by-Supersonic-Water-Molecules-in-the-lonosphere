load('READdate480-new.mat')
load('ELH94.34K-60-62-fuhe-shuyun-angle-480km-diff-new-gradient-10-0.mat');
load('Nr194.34K-60-62-fuhe-shuyun-angle-480km-new-gradient-10-0.mat');
load('Nr294.34K-60-62-fuhe-shuyun-angle-480km-new-gradient-10-0.mat');
h = [-100 : 100]' .* 300 .* ones(201,1001);
sx = [-40 .* 10.^3 + 4000 .* (80 - 60) : 80 : 40 .* 10.^3 + 4000 .* (80 - 60)] .* ones(201,1001); 
hcz = [-300 : 100]' .* 50 .* ones(401,4001);
sxcz = [-40 .* 10.^3 + 4000 .* (80 - 60) : 20 : 40 .* 10.^3 + 4000 .* (80 - 60)] .* ones(401,4001); 
h = h(:);
sx = sx(:);
ELH = ELH(:);
Nrz1 =Nrz1(:);
Nrz2 = Nrz2(:);

G = scatteredInterpolant(sx,h,Nrz1);
Q = scatteredInterpolant(sx,h,Nrz2);
F = scatteredInterpolant(sx,h,ELH);
ELHcz = F(sxcz,hcz);
Nr1 = G(sxcz,hcz);
Nr2 = Q(sxcz,hcz);
ELHcz(ELHcz<10.^(-6)) = 10.^(-6);
Nr1(Nr1<1) = 1;
Nr2(Nr2<1) = 1;
Nr1 = Nr1(:,:);
Nr2 = Nr2(:,:);
ELH = ELHcz(:,:);
% x = [1 : 1001];
% y = [1 : 201]';
% pcolor(x,y,Nez)
% shading flat
%READdate2
height = [READdate(:,1)]';
height2 = [465 : 0.05 : 485];
READdate2 = interp1(height,READdate,height2);
Neh = READdate2(:,2);
arf1h = READdate2(:,3);
arf2h = READdate2(:,4);
arf3h = READdate2(:,5);
arf4h = READdate2(:,6);
arf5h = READdate2(:,7);
arf6h = READdate2(:,8);
Teh = READdate2(:,9);
O = READdate2(:,10);
N2 = READdate2(:,11);
O2 = READdate2(:,12);
Tih = READdate2(:,13);

e = 1.6022 .* 10.^(-19);
me = 9.10956 .* 10.^(-31);
kb = 1.38 .* 10.^(-23);
mii = 16 .* me .* 1837;
E0 = 8.854 .* 10.^(-12);
u0 = 4 .* pi .* 10.^(-7);
Wpeh = (Neh .* e.^2 ./ (E0 .* me)).^(0.5);
Wpih = Wpeh ./ (1837 .* 16).^0.5;
arf = Nr1 ./ Neh;
arf0 = Nr2 ./ Neh;
Wpih = ((8./9) .* (arf0 + arf) .* Wpih.^2 + (arf1h - arf0 - arf)  .* Wpih.^2 + (8./7) .* arf2h .* Wpih.^2 + 8 .* arf3h .* Wpih.^2 + 4 .* arf4h .* Wpih.^2 + 0.5 .* arf5h .* Wpih.^2 + 8./15 .* arf6h .* Wpih.^2).^0.5;
Wce = 2 .* pi .* 1.187 .* 10.^6;
B0 = me .* Wce ./ e;
Wci = 2 .* pi .* 41.2;
W0 = 2 .* pi .* 94340;
beta = 4.2 .* 10.^(-6);
c = 3 .* 10.^8;
uc = 4 .* 10.^3;
vt = 0.1 .* 10.^3;
mi = 16;
mr = 18;
mring = 18 .* me .* 1837;
WLH = (Wpih.^2 .* Wce.^2 ./ (Wpeh.^2 + Wce.^2)).^0.5;
ven = 9.32 .* 10.^(-12) .* N2 .* (1 - 3.44 .* 10.^(-5) .* Teh) + 1.21 .* 10.^(-10) .* O2 .* (1 + 2.15 .* 10.^(-12) .* Teh .^0.5) .* Teh + 5.49 .* 10.^(-10) .* O .* Teh.^(0.5);
vei = 54 .* Neh ./ Teh.^1.5 ./ 10.^6;
vin = 6.64 .* 10.^(-16) .* O2 + 3.67 .* 10.^(-17) .* O .* Tih.^(0.5) .* (1 - 0.064 .* log10(Tih)).^2 + 6.82 .* 10.^(-16) .* N2;
veh = ven + vei;
vih = vin + vei;

W1 = 2 .* pi .* 300;
k1 = (W1 .* Wpeh.^2 ./ c.^2 ./ (Wce - W1)).^0.5;
% W0 = 2;
k0x = W0 ./ uc;

De1 = Wpeh.^2 ./ Wce.^2;
De2 = Wpeh.^2 ./ W0.^2;
De2g = 2 .* Wpeh.^2 ./ W0.^3;
Di1 = (8./9) .* arf0 .* Wpih.^2 ./ W0.^2 + (arf1h - arf - arf0) .* Wpih.^2 ./ W0.^2 + (8./7) .* arf2h .* Wpih.^2 ./ W0.^2 + 8 .* arf3h .* Wpih.^2 ./ W0.^2 + 4 .* arf4h .* Wpih.^2 ./ W0.^2 + 0.5 .* arf5h .* Wpih.^2 ./ W0.^2 + 8./15 .* arf6h .* Wpih.^2 ./ W0.^2;
Di2 = arf .* (mi ./ mr) .* Wpih.^2 .* uc.^1.5 ./ (4 .* W0.^2 .* vt.^1.5);
Di1g = 2 .* ((8./9) .* arf0 .* Wpih.^2 ./ W0.^3 + (arf1h - arf - arf0) .* Wpih.^2 ./ W0.^3 + (8./7) .* arf2h .* Wpih.^2 ./ W0.^3 + 8 .* arf3h .* Wpih.^2 ./ W0.^3 + 4 .* arf4h .* Wpih.^2 ./ W0.^3 + 0.5 .* arf5h .* Wpih.^2 ./ W0.^3 + 8./15 .* arf6h .* Wpih.^2 ./ W0.^3);
Di2g = 2 .* arf .* (mi ./ mr) .* Wpih.^2 .* uc.^1.5 ./ (4 .* W0.^3 .* vt.^1.5);

aa = De2g .* (De1 + De2);
bb = -(De2g + Di1g + Di2g) .* (De1 + De2) + De2g .* (1 - Di1 - Di2 - De2);
cc = -(Di1g + Di2g + De2g) .* (1 - Di1 - Di2 - De2) + Di2 .* Di2g;

sintheta2jj = (-bb - (bb.^2 - 4 .* aa .* cc).^0.5) ./ (2 .* aa);
sintheta = (sintheta2jj).^0.5;

k0 = k0x ./ sintheta;
k0z = k0 .* (1 - sintheta.^2).^0.5;

W = W0 - W1;
kx = k0x;
kz = k0z - k1;
k = (kx.^2 + kz.^2).^0.5;
arf_sum = arf + arf0;
De2g_idler = 2 .* Wpeh.^2 ./ W.^3;
Di1g_idler = 2 .* ((8./9) .* arf_sum .* Wpih.^2 ./ W.^3 + (arf1h - arf_sum) .* Wpih.^2 ./ W.^3 + (8./7) .* arf2h .* Wpih.^2 ./ W.^3 + 8 .* arf3h .* Wpih.^2 ./ W.^3 + 4 .* arf4h .* Wpih.^2 ./ W.^3 + 0.5 .* arf5h .* Wpih.^2 ./ W.^3 + 8./15 .* arf6h .* Wpih.^2 ./ W.^3);

Er = k1.^2 .* c.^2 ./ W1.^2;

sigema_P = e.^2 .* Neh ./ me .* (veh ./ (veh.^2 + Wce.^2));
sigema_H = e.^2 .* Neh ./ me .* (Wce ./ (veh.^2 + Wpeh.^2));

lzb = 1997;
ELH = 1.* ELHcz(:,lzb);
D1_whistler = W1.^2 + W1 .* Wpeh.^2 ./ Wce - k1.^2 .* c.^2;
D1_whistler_g = 2 .* W1 + Wpeh.^2 ./ Wce;
epsilon_LH = 1 + Wpeh.^2 ./ Wce.^2 - Wpeh.^2 ./ W.^2 .* kz(:,lzb).^2 ./ k(:,lzb).^2 - Wpih(:,lzb).^2 ./ W.^2;
epsilon_LH_g = 2 .* Wpeh.^2 ./ W.^3 .* kz(:,lzb).^2 ./ k(:,lzb).^2 + 2 .* Wpih(:,lzb).^2 ./ W.^3;
arf_grow = Wpeh.^2 .* e ./ (2 .* me .* W .* k(:,lzb).^2) .* ((k0x.^2 ./ Wce.^2 - k0z(:,lzb) .* k1 ./ (W1 .* W0)) .* kx ./ Wce + (-k1 .* k0x ./ (W1 .* Wce) + k0x .* k0z(:,lzb) ./ (W0 .* Wce)) .* kz(:,lzb) ./ W - k0z(:,lzb) .* k1 .* kx .* W ./ (Wce.^2 .* W0 .* W1));
arf1_grow_c = W1 .* e .* k0(:,lzb).^3 ./ (2 .* me .* Wce.^2) .* (W0 .* (1 - Wpih(:,lzb).^2 ./ W.^2) + W .* (1 - Wpih(:,lzb).^2 ./ W0.^2));

% ELH(ELH<=10.^(-5)) = 10.^(-6);
ELHR2Dtu = 20 .* log10(ELH ./ 10.^(-6)); 
ELHR2Dtu_2D = 20 .* log10(100.* ELHcz ./ 10.^(-6)); 
% W_LH = 0.25 .*  E0 .* W .* (De2g_idler .* (kz(:,2000).^2 ./ k(:,2000).^2) + Di1g_idler(:,2000)) .* (k(:,2000) .* phi).^2;
% W_LH0 = 0.25 .*  E0 .* W0 .* (De2g .* (1 - sintheta(:,2000).^2) + Di1g(:,2000) + Di2g(:,2000)) .* ELH(:,2000).^2;
% W_LHs = W_LH0 - W_LH;
E1x_t = [];
E1y_t = [];
H1x_t = [];
H1y_t = [];
n = 401;
dt = 1 .* 10.^(-7);
E1x = 10.^(-40) .* ones(n,1);
E1y = 10.^(-40) .* ones(n,1);
H1x = 10.^(-40) .* ones(n,1);
H1y = 10.^(-40) .* ones(n,1);
% E1x = zeros(n,1);
% E1y = zeros(n,1);
% H1x = zeros(n,1);
% H1y = zeros(n,1);
nt = 60.*10.^4;
dz = 50;

for t = 1 : nt
     E1x(1,:) = 10.^(-5) .* sin(W1 .* t .* dt);
     E1y(1,:) = 10.^(-5) .* (-cos(W1 .* t .* dt));
  
     phi0 = ELH ./ k0(:,lzb);
     phi = arf_grow .* phi0 .* E1x ./ epsilon_LH;
     
     J1x = E1x .* sigema_P + E1y .* sigema_H;%离子近似不动
     J1y = E1y .* sigema_P - E1x .* sigema_H;
     
     H1y(1:n-1,:) = H1y(1:n-1,1) - (dt ./ u0) .* (E1x(2:n,1)-E1x(1:n-1,1)) ./ dz;
%      E1x(2:n-1,:) = E1x(2:n-1,1)-(dt ./ E0 ./ Er(2:n-1,1)) .* ((H1y(2:n-1,1)-H1y(1:n-2,1))/dz)-...
%                   (dt ./ E0 ./ Er(2:n-1,:)) .* ((J1x(2:n-1,:) + J1x(1:n-2,:))./2);
              
     E1x(2:n-1,:) = E1x(2:n-1,1)-(dt ./ E0 ./ Er(2:n-1,1)) .* ((H1y(2:n-1,1)-H1y(1:n-2,1))./dz)-...
                  (dt ./ E0 ./ Er(2:n-1,:)) .* J1x(2:n-1,:);
     E1x(n,:) = E1x(n,1) - W1 ./ k1(n,:) .* (E1x(n,1) - E1x(n-1,1)) ./ dz .* dt;         
     H1x(1:n-1,:) = H1x(1:n-1,1) - (dt ./ u0) .* (E1y(2:n,1)-E1y(1:n-1,1)) ./ dz;
 
     E1y(2:n-1,:) = E1y(2:n-1,1)-(dt ./ E0 ./ Er(2:n-1,1)) .* ((H1x(2:n-1,1)-H1x(1:n-2,1))./dz)-...
                  (dt ./ E0 ./ Er(2:n-1,1)) .* J1y(2:n-1,1);
     E1y(n,:) = E1y(n,1) - W1 ./ k1(n,:) .* (E1y(n,1) - E1y(n-1,1)) ./ dz .* dt;
     

     whistler_growth = ((arf_grow .* arf1_grow_c .* phi0.^2 ./ (D1_whistler_g .* epsilon_LH_g)).^0.5);
     whistler_group = 2 .* k1 .* c.^2 ./ (2 .* W1 + Wpeh.^2 ./ Wce);
     whistler_dump_w = veh .* W1 .* Wpeh.^2 ./ (2 .* k1 .* c.^2 .* Wce.^2) .* whistler_group;
     
     W_whistler = 0.25 .* E0 .* (E1x.^2 + E1y.^2) .* Er + 0.25 .* u0 .* (H1x.^2 + H1y.^2);
     W_LH0 = 0.25 .*  E0 .* W0 .* (De2g .* (1 - sintheta(:,lzb).^2) + Di1g(:,lzb) + Di2g(:,lzb)) .* ELH.^2;
     W_LH = 0.25 .*  E0 .* W .* (De2g_idler .* (kz(:,lzb).^2 ./ k(:,lzb).^2) + Di1g_idler(:,lzb)) .* (k(:,lzb) .* phi).^2;
     
     detW1 = 0.25 .* E0 .* ((E1x(1:n-1,1) .* exp((whistler_growth(1:n-1,1) - whistler_dump_w(1:n-1,:)).* dt)).^2 + (E1y(1:n-1,1) .* exp((whistler_growth(1:n-1,1) - whistler_dump_w(1:n-1,:)).*dt)).^2) .* Er(1:n-1,1) + ...
         0.25 .* u0 .* ((H1x(1:n-1,1) .* exp((whistler_growth(1:n-1,1) - whistler_dump_w(1:n-1,:)).*dt)).^2 + (H1y(1:n-1,1) .* exp((whistler_growth(1:n-1,1) - whistler_dump_w(1:n-1,:)).*dt)).^2) - ...
         0.25 .* E0 .* (E1x(1:n-1,1).^2 + E1y(1:n-1,1).^2) .* Er(1:n-1,1) - 0.25 .* u0 .* (H1x(1:n-1,1).^2 + H1y(1:n-1,1).^2);
     detW2 = W_LH0(1:n-1,1) - W_LH(1:n-1,1);
     detW2(detW2<0) = 0;
     
     CC = detW1 <= detW2;
     DD = detW1 > detW2;
     H1x(1:n-1,:) = H1x(1:n-1,:) .* exp((whistler_growth(1:n-1,:) - whistler_dump_w(1:n-1,:)).*dt) .* CC + H1x(1:n-1,:) .* (1 + detW2 ./ W_whistler(1:n-1,:)).^0.5 .* DD .* exp(-whistler_dump_w(1:n-1,:) .* dt);
     H1y(1:n-1,:) = H1y(1:n-1,:) .* exp((whistler_growth(1:n-1,:) - whistler_dump_w(1:n-1,:)).*dt) .* CC + H1y(1:n-1,:) .* (1 + detW2 ./ W_whistler(1:n-1,:)).^0.5 .* DD .* exp(-whistler_dump_w(1:n-1,:) .* dt);
     E1x(2:n-1,:) = E1x(2:n-1,:) .* exp((whistler_growth(2:n-1,:) - whistler_dump_w(2:n-1,:)).*dt) .* CC(2:n-1,:) + E1x(2:n-1,:) .* (1 + detW2(2:n-1,:) ./ W_whistler(2:n-1,:)).^0.5 .* DD(2:n-1,:) .* exp(-whistler_dump_w(2:n-1,:) .* dt);
     E1y(2:n-1,:) = E1y(2:n-1,:) .* exp((whistler_growth(2:n-1,:) - whistler_dump_w(2:n-1,:)).*dt) .* CC(2:n-1,:) + E1y(2:n-1,:) .* (1 + detW2(2:n-1,:) ./ W_whistler(2:n-1,:)).^0.5 .* DD(2:n-1,:) .* exp(-whistler_dump_w(2:n-1,:) .* dt);
     W_LH0(1:n-1,:) = W_LH0(1:n-1,:) - detW1 .* CC - detW2 .* DD;
     W_LH0(W_LH0<0) = 0;
     ELH = (W_LH0 ./ (1./4 .* E0 .* W0 .* (De2g .* (1 - sintheta(:,lzb).^2) + Di1g(:,lzb) + Di2g(:,lzb)))).^0.5;
     
     E1x_t = [E1x_t; E1x(n-1,:)];
     E1y_t = [E1y_t; E1y(n-1,:)];
     H1x_t = [H1x_t; H1x(n-1,:)];
     H1y_t = [H1y_t; H1y(n-1,:)];
     
      N_filter = 200; % 每50步滤波一次。这个值可以调整，越小滤波越频繁，但也更耗计算。
     
     if mod(t, N_filter) == 0
         % 对电场和磁场分量应用低通滤波
         E1x = applyLowPass(E1x);
         E1y = applyLowPass(E1y);
         H1x = applyLowPass(H1x);
         H1y = applyLowPass(H1y);
         
         % 可选：打印信息以便调试，确认滤波在执行
         % fprintf('Applied low-pass filter at time step t = %d\n', t);
     end


end
plot(height2,E1x);
plot(height2,H1y);
plot(height2,E1y);

pt = [1:nt];
plot(pt,E1x_t);
% plot(pt,(Er(n-1,:)).^0.5.*E1x_t.^2)

function smoothed_field = applyLowPass(field)
    % 对一个一维场向量应用三点低通滤波 [0.25, 0.5, 0.25]
    % 输入: field (一维向量)
    % 输出: smoothed_field (滤波后的一维向量)
    
    n = length(field);
    smoothed_field = zeros(size(field));
    
    % 处理内部点（第2个点到倒数第2个点）
    for i = 2:n-1
        smoothed_field(i) = 0 * field(i-1) + 0.9 * field(i) + 0.1 * field(i+1);
    end
    
    % 处理边界点（简单复制，避免引入边界误差）
    smoothed_field(1) = field(1);
    smoothed_field(n) = field(n);
end