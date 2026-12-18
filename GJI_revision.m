
clc;clear;

%%%模拟周不稳定的信号的NMWT小波结果
n=(1:720)';
t=linspace(1962,2022,720)';
T1=6*12;   
A=0.12;
y1=A*cos(2*pi/T1*n+pi/3);
T2=6*12+1/240*n;
y2=A*cos(2*pi./T2.*n+pi/3);

figure(1);subplot(421);plot(t,y1); hold on;plot(t,y2,'r-');

c1=cwt(y1,30:96,'morl');
y11=real(c1);y12=abs(c1);

z1=zeros(length(y12(1,:)),1);z2=zeros(length(y12(1,:)),1);
 for i=1:length(z2),
     zz2(i)=find(y12(:,i)==max(y12(1:67,i)));    %每一列中最大值所在的位置；
     z2(i)=(30+zz2(i));    %最大值位置所在的尺度
     z1(i)=2*(y11(zz2(i),i))./sqrt(z2(i));   %每一列中的最大值；  
 end;   

subplot(423); imagesc(t,(30:96)/12,y12);hold on; plot(t,z2/12);colormap('jet');colorbar;
subplot(425); imagesc(t,(30:96)/12,y11);hold on; plot(t,z2/12);colormap('jet');colorbar;

subplot(427);plot(t,y1); hold on;plot(t,z1);

c2=cwt(y2,30:96,'morl');
y21=real(c2);y22=abs(c2);

z1=zeros(length(y22(1,:)),1);z2=zeros(length(y22(1,:)),1);
 for i=1:length(z2),
     zz2(i)=find(y22(:,i)==max(y22(1:67,i)));    %每一列中最大值所在的位置；
     z2(i)=(30+zz2(i));    %最大值位置所在的尺度
     z1(i)=2*(y21(zz2(i),i))./sqrt(z2(i));   %每一列中的最大值；  
 end;   


subplot(424); imagesc(t,(30:96)/12,y22);hold on; plot(t,z2/12);colormap('jet');colorbar;      
subplot(426); imagesc(t,(30:96)/12,y21);hold on; plot(t,z2/12);colormap('jet');colorbar;
        
subplot(428);plot(t,y2); hold on;plot(t,z1);





%%%%%%%%%%%提取日长以及液核流模型预言的日长变化中的6年信号

%%%%观测的日长变化小波谱（去除AAM效应）：提取其中的6年信号
 z=load('E:\EOP数据\LOD_AAM1.txt');    %1962~2018去除大气角动量的日长数据。
 Time=linspace(1962,2017.5, 20593)';
 [c,l]=wavedec(z,15,'db45');
 a11=wrcoef('a',c,l,'db45',11);
 xx=z-a11;
 c1=cwt(xx,365:30:3650,'morl');
 y1=real(c1);y2=abs(c1);
         
 figure(2);subplot(211);imagesc(Time,(365:30:3650)/365,y1);colorbar;colormap('jet');hold on;

  zz1=zeros(length(y2(1,:)),1);zz2=zeros(length(y2(1,:)),1);
 for i=1:length(zz2),
     zz2(i)=find(y2(:,i)==max(y2(55:70,i)));    %每一列中最大值所在的位置；
     z22(i)=(12+zz2(i))*30;    %最大值位置所在的尺度
     zz1(i)=2*(y1(zz2(i),i))./sqrt(z22(i));   %每一列中的最大值；  
 end;   
figure(2);subplot(211); hold on; plot(Time,z22/365);
          subplot(212); plot(Time,zz1);

          
 %%%%由chaos7模型和gvo-lascco数据得到的日长数据
  
  LOD1=load('E:\EOP数据\LOD_cov-obs-x2_chaos7.dat');          %%%chaos7日长数据
  LOD2=load('E:\EOP数据\LOD_cov-obs-x2_gvo_lasso.dat');       %%%%  cov-obs-x2gvo_lasso日长数据
  
  t1=LOD1(1:283,1); LOD1=LOD1(1:283,2);      %%%%1880年至今的chaos7日长数据，该数据采样率为0.5年
  
  t2=LOD2(1:711,1); LOD2=LOD2(1:711,2);     %%%%1880年至今的cov-obs-x2gvo_lasso日长数据，该数据采样率为0.2年
  
  figure(3);subplot(231);plot(t1,LOD1); hold on;plot(t2,LOD2,'r-');
  
  fill([1960 2020 2020 1960],[-15 -15 -5 -5],'g','facealpha',0.5);
  

%%%%这里我们进一步考虑1960年之后的预测的日长变化

%%% 对于Chaos_7数据 1960年之后的数据：161-283    采样间隔0.5年
%%% 对于GVO数据 1960年之后的数据：401-711

LOD1=LOD1(161:283);
LOD2=LOD2(401:711);


%%%%%  NMWT谱分析  
  [c,l]=wavedec(LOD1,8,'db45');
  a51=wrcoef('a',c,l,'db45',5);
  
 figure(3); subplot(231); hold on; plot(t1(161:283),a51);
  
  [c,l]=wavedec(LOD2,10,'db45');
  a61=wrcoef('a',c,l,'db45',6);
 figure(3); subplot(231);hold on;plot(t2(401:711),a61);

  res_1=LOD1-a51;  %chaos model
  res_2=LOD2-a61;  %GVO model
  
figure(3);subplot(234);plot(t1(161:283),res_1);hold on; plot(t2(401:711),res_2,'r-');
  
c2=cwt(res_1, 8.0:0.01:15,'morl');

yy1=real(c2);yy2=abs(c2);


 zzz1=zeros(length(yy2(1,:)),1);zzz2=zeros(length(yy2(1,:)),1);
  for i=1:length(zzz2),
      zzz2(i)=find(yy2(:,i)==max(yy2(300:500,i)));    %每一列中最大值所在的位置；
      zz22(i)=(800+zzz2(i))*0.01;    %最大值位置所在的尺度
      zzz1(i)=2*(yy1(zzz2(i),i))./sqrt(zz22(i));   %每一列中的最大值；  
  end;   

figure(3);subplot(232);imagesc(t1(161:283),(8.0:0.01:15)*0.5,yy1);colormap('jet');
          subplot(232); hold on; plot(t1(161:283),zz22*0.5);

  subplot(235);plot(t1(161:283),zzz1);

c3=cwt(res_2, 15:0.1:38,'morl');

yyy1=real(c3);yyy2=abs(c3);

 zzzz1=zeros(length(yyy2(1,:)),1);zzzz2=zeros(length(yyy2(1,:)),1);
  for i=1:length(zzzz2),
      zzzz2(i)=find(yyy2(:,i)==max(yyy2(120:180,i)));    %每一列中最大值所在的位置；
      zzz22(i)=(150+zzzz2(i))*0.1;    %最大值位置所在的尺度
      zzzz1(i)=2*(yyy1(zzzz2(i),i))./sqrt(zzz22(i));   %每一列中的最大值；  
  end;   

figure(3);subplot(233);imagesc(t2(401:711),(15:0.01:38)*0.2,yyy1);colormap('jet');
          subplot(233);hold on; plot(t2(401:711),zzz22*0.2);

     subplot(236);plot(t2(401:711),zzzz1);



%%%%%%比较6年信号的标准化序列

X1=(zz1-mean(zz1))./std(zz1);
X2=(zzz1-mean(zzz1))./std(zzz1);
X3=(zzzz1-mean(zzzz1))./std(zzzz1);

figure(10);plot(Time,X1); hold on; plot(t1(161:283),X2);plot(t2(401:711),X3);


%%%%%%%%%%%提取日长以及液核流模型预言的日长变化中的8.6年信号
%%%%观测的日长变化小波谱（去除AAM效应）：提取其中的8.6年信号
 z=load('E:\EOP数据\LOD_AAM1.txt');    %1962~2018去除大气角动量的日长数据。
 Time=linspace(1962,2017.5, 20593)';
 [c,l]=wavedec(z,15,'db45');
 a11=wrcoef('a',c,l,'db45',11);
 xx=z-a11;
 c1=cwt(xx,365:30:3650,'morl');
 y1=real(c1);y2=abs(c1);
         
 figure(4);subplot(211);imagesc(Time,(365:30:3650)/365,y1);colorbar;colormap('jet');hold on;

  zz1=zeros(length(y2(1,:)),1);zz2=zeros(length(y2(1,:)),1);
 for i=1:length(zz2),
     zz2(i)=find(y2(:,i)==max(y2(80:100,i)));    %每一列中最大值所在的位置；
     z22(i)=(12+zz2(i))*30;    %最大值位置所在的尺度
     zz1(i)=2*(y1(zz2(i),i))./sqrt(z22(i));   %每一列中的最大值；  
 end;   
figure(4);subplot(211); hold on; plot(Time,z22/365);
          subplot(212); plot(Time,zz1);

          
 %%%%由chaos7模型和gvo-lascco数据得到的日长数据
  
  LOD1=load('E:\EOP数据\LOD_cov-obs-x2_chaos7.dat');          %%%chaos7日长数据
  LOD2=load('E:\EOP数据\LOD_cov-obs-x2_gvo_lasso.dat');       %%%%  cov-obs-x2gvo_lasso日长数据
  
  t1=LOD1(1:283,1); LOD1=LOD1(1:283,2);      %%%%1880年至今的chaos7日长数据，该数据采样率为0.5年
  
  t2=LOD2(1:711,1); LOD2=LOD2(1:711,2);     %%%%1880年至今的cov-obs-x2gvo_lasso日长数据，该数据采样率为0.2年
  
  figure(5);subplot(231);plot(t1,LOD1); hold on;plot(t2,LOD2,'r-');
  
  fill([1960 2020 2020 1960],[-15 -15 -5 -5],'g','facealpha',0.5);
  

%%%%这里我们进一步考虑1960年之后的预测的日长变化

%%% 对于Chaos_7数据 1960年之后的数据：161-283    采样间隔0.5年
%%% 对于GVO数据 1960年之后的数据：401-711

LOD1=LOD1(161:283);    %%%Chaos_7 model
LOD2=LOD2(401:711);    %%%GVO data


%%%%%  NMWT谱分析  
  [c,l]=wavedec(LOD1,8,'db45');
  a51=wrcoef('a',c,l,'db45',5);
  
 figure(5); subplot(231); hold on; plot(t1(161:283),a51);
  
  [c,l]=wavedec(LOD2,10,'db45');
  a61=wrcoef('a',c,l,'db45',7);
 figure(5); subplot(231);hold on;plot(t2(401:711),a61);

  res_1=LOD1-a51;  %chaos model
  res_2=LOD2-a61;  %GVO model
  
figure(5);subplot(234);plot(t1(161:283),res_1);hold on; plot(t2(401:711),res_2,'r-');
  
c2=cwt(res_1, 8.0:0.01:20,'morl');

yy1=real(c2);yy2=abs(c2);

zzz1=zeros(length(yy2(1,:)),1);zzz2=zeros(length(yy2(1,:)),1);
  for i=1:length(zzz2),
      zzz2(i)=find(yy2(:,i)==max(yy2(800:1000,i)));    %每一列中最大值所在的位置；
      zz22(i)=(800+zzz2(i))*0.01;    %最大值位置所在的尺度
      zzz1(i)=2*(yy1(zzz2(i),i))./sqrt(zz22(i));   %每一列中的最大值；  
  end;   

figure(5);subplot(232);imagesc(t1(161:283),(8.0:0.01:20)*0.5,yy1);colormap('jet');
          subplot(232); hold on; plot(t1(161:283),zz22*0.5);

  subplot(235);plot(t1(161:283),zzz1);



%%%%%GVO data 

c3=cwt(res_2, 20:0.1:60,'morl');

yyy1=real(c3);yyy2=abs(c3);

 zzzz1=zeros(length(yyy2(1,:)),1);zzzz2=zeros(length(yyy2(1,:)),1);
  for i=1:length(zzzz2),
      zzzz2(i)=find(yyy2(:,i)==max(yyy2(200:300,i)));    %每一列中最大值所在的位置；
      zzz22(i)=(200+zzzz2(i))*0.1;    %最大值位置所在的尺度
      zzzz1(i)=2*(yyy1(zzzz2(i),i))./sqrt(zzz22(i));   %每一列中的最大值；  
  end;   

figure(5);subplot(233);imagesc(t2(401:711),(20:0.01:60)*0.2,yyy1);colormap('jet');
          subplot(233);hold on; plot(t2(401:711),zzz22*0.2);

     subplot(236);plot(t2(401:711),zzzz1);

          %}

Y1=(zz1-mean(zz1))./std(zz1);
Y2=(zzz1-mean(zzz1))./std(zzz1);
Y3=(zzzz1-mean(zzzz1))./std(zzzz1);

figure(11);plot(Time,Y1); hold on; plot(t1(161:283),Y2);plot(t2(401:711),Y3);



%%%%%%%地幔底部电导率与液核电导率的关系
clc;clear;
A=1.9*10^17;
T=6*365*24*3600;
Br=0.69*10^(-3);
I=1.7*10^(-5);
R=3.48*10^6;
miu=4*pi*10^(-7);
sigf=(0.1:0.01:14)*10^5; sigf=sigf';

sigm=2*sigf*A^2./((sqrt(2)*A-sqrt(sigf*T/pi/miu)*Br^2*R^3*I).^2);
figure(12);
semilogy(sigf,sigm); hold on;

fill([0.9*10^6 1.25*10^6 1.25*10^6 0.9*10^6],[10^2 10^2 10^6 10^6],'g','facealpha',0.5);
fill([0*10^5 1.4*10^6 1.4*10^6 0*10^5],[10^4 10^4 10^5 10^5],'g','facealpha',0.5);

Br1=0.5*10^(-3);Br2=0.6*10^(-3);
sigm1=2*sigf*A^2./((sqrt(2)*A-sqrt(sigf*T/pi/miu)*Br1^2*R^3*I).^2);
sigm2=2*sigf*A^2./((sqrt(2)*A-sqrt(sigf*T/pi/miu)*Br2^2*R^3*I).^2);

figure(13);
semilogy(sigf,sigm); hold on;semilogy(sigf,sigm1);semilogy(sigf,sigm2);
fill([0.9*10^6 1.25*10^6 1.25*10^6 0.9*10^6],[10^2 10^2 10^6 10^6],'g','facealpha',0.5);
fill([0*10^5 1.4*10^6 1.4*10^6 0*10^5],[10^4 10^4 10^5 10^5],'g','facealpha',0.5);
















          
