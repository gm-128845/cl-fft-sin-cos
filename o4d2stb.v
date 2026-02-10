`timescale 1ps/1ps
module o4d2stb();
  parameter n = 8;
  reg [n:0] ta;
  wire signed  [n-1:0] sa;
  o4d2s  #(n) tb0 (ta[n-1:0],sa);
  integer fd;
  initial begin
    fd=$fopen("sadif.m","w");
    $fdisplay(fd,"sa=zeros(1,%d);",(1<<n));
    for (ta = 0; ta < (1'b1 << n); ta = ta + 1)
      #1 $fdisplay(fd,"sa(%d)=%f;",$time,{1'b0,sa}*1.0/(1<<n));
    $fdisplay(fd,"t=1:%d;",(1<<n));
    $fdisplay(fd,"sreal=sinpi((t-1)*2/%d);",(1<<(n+2)));
    $fdisplay(fd,"dif=sa-sreal;");
    $fdisplay(fd,"mean(dif)");
    $fdisplay(fd,"mean(abs(dif))");
    $fdisplay(fd,"max(abs(dif))");
    $fdisplay(fd,"mean(dif(1:%d))",(1<<(n-2)));
    $fdisplay(fd,"mean(abs(dif(1:%d)))",(1<<(n-2)));
    $fdisplay(fd,"max(abs(dif(1:%d)))",(1<<(n-2)));
    $fdisplay(fd,"mean(dif(%d:%d))",(1<<(n-2))+1,(1<<(n-1)));
    $fdisplay(fd,"mean(abs(dif(%d:%d)))",(1<<(n-2))+1,(1<<(n-1)));
    $fdisplay(fd,"max(abs(dif(%d:%d)))",(1<<(n-2))+1,(1<<(n-1)));
    $fdisplay(fd,"mean(dif(%d:%d))",(1<<(n-1))+1,(1<<(n-2))*3);
    $fdisplay(fd,"mean(abs(dif(%d:%d)))",(1<<(n-1))+1,(1<<(n-2))*3);
    $fdisplay(fd,"max(abs(dif(%d:%d)))",(1<<(n-1))+1,(1<<(n-2))*3);
    $fdisplay(fd,"mean(dif(%d:%d))",(1<<(n-2))*3+1,(1<<n));
    $fdisplay(fd,"mean(abs(dif(%d:%d)))",(1<<(n-2))*3+1,(1<<n));
    $fdisplay(fd,"max(abs(dif(%d:%d)))",(1<<(n-2))*3+1,(1<<n));
    $fdisplay(fd,"subplot(3,1,1);");
    $fdisplay(fd,"plot(t,sa);");
    $fdisplay(fd,"subplot(3,1,2);");
    $fdisplay(fd,"plot(t,dif);");
    $fdisplay(fd,"subplot(3,1,3);");
    $fdisplay(fd,"plot(t,sreal);");
    $fclose(fd);
    end
endmodule