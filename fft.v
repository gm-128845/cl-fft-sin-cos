module fft #(
    parameter n=4,
    parameter ld=8
) (
    input  wire[2*(1'b1<<n)*ld-1:0]in,
    output  wire[2*(1'b1<<n)*ld-1:0]out
);
    wire[2*(1'b1<<n)*ld-1:0]exin;
    exchange #(n,ld) ex(in,exin);
    butterfly #(n,ld) bf(exin,out); 
endmodule

module exchange #(
    parameter n=4,
    parameter ld=8
) (
    input  wire[2*(1'b1<<n)*ld-1:0]in,
    output  wire [2*(1'b1<<n)*ld-1:0]out
);
    wire   [n-1:0]num[(1'b1<<n)-1:0];
    genvar  i;
    genvar j;
    generate
        for (i=0;i<((1'b1<<n));i=i+1) begin:change
            for (j=0;j<n;j=j+1) begin:ex
              assign   num[i][n-j-1]=i[j];
            end
           assign  out[2*ld*i+:2*ld]=in[2*ld*num[i]+:2*ld];
        end
    endgenerate 
endmodule

module butterfly #(
    parameter n=4,
    parameter ld=8
) (
    input  wire[2*(1'b1<<n)*ld-1:0]in,
    output wire[2*(1'b1<<n)*ld-1:0]out
);
    wire[2*(1'b1<<n)*ld-1:0]exin;
    wire[(1'b1<<n)*ld-1:0]wb;
    genvar i,j;    
    generate
        if (n==1) begin:bf_end
            xad #(ld)xad0(in,out);
        end else begin:bf_recursion
            butterfly #(n-1,ld) bf0(in[2*(1'b1<<n)*ld-1:(1'b1<<n)*ld],exin[2*(1'b1<<n)*ld-1:(1'b1<<n)*ld]); 
            butterfly #(n-1,ld) bf1(in[(1'b1<<n)*ld-1:0],exin[(1'b1<<n)*ld-1:0]);
            for (i=0;i<(1'b1<<(n-1));i=i+1) begin:wb_xa_i
                wmb #(n,i,ld) wmbi(exin[2*ld*i+(1'b1<<n)*ld +:2*ld],wb[2*ld*i+:2*ld]);
                xad #(ld)xadi({wb[2*ld*i+:2*ld],exin[2*ld*i+:2*ld]},{out[2*ld*i+(1'b1<<n)*ld +:2*ld],out[2*ld*i+:2*ld]});
            end
        end
    endgenerate 
endmodule

module xad #(
    parameter ld=8
) (
    input  wire[4*ld-1:0]in,
    output  wire[4*ld-1:0]out
);
    assign out[0 +:ld]=$signed(in[0 +:ld])+$signed(in[ld*2 +:ld]);
    assign out[ld +:ld]=$signed(in[ld +:ld])+$signed(in[ld*3 +:ld]);
    assign out[ld*2 +:ld]=$signed(in[0 +:ld])-$signed(in[ld*2 +:ld]);
    assign out[ld*3 +:ld]=$signed(in[ld +:ld])-$signed(in[ld*3 +:ld]);
endmodule

module wmb #(
    parameter n=4,
    parameter i=1,
    parameter ld=8
) (
    input  wire[2*ld-1:0]in,
    output wire[2*ld-1:0]out
);
    wire signed[ld-1:0]ca,sa;
    generate
        if (i==0) begin:s0
            assign out=in;
        end else if((1'b1<<(n-2))==i) begin:s1
            assign out[ld-1:0]=in[ld +:ld];
            assign out[ld*2-1:ld]=-in[0 +:ld];
        end else begin:s2
            w2cs #(n,i,ld)cs(ca,sa);
            //w(n,i)=e^(j*-2*pi*i/(1<<n))=cos(-2*pi*i/(1<<n))+j*sin(-2*pi*i/(1<<n))=cos(2*pi*i/(1<<n))-j*sin(2*pi*i/(1<<n))=ca-j*sa
            //a=2*pi*i/(1<<n),i in for (i=0;i<(1'b1<<(n-1));i=i+1),a in[n,pi),ca in[-1,i),sa in[0,1],xx.xx... in[-2,2)
            //w(n,i)*(a+j*b)=(ca-j*sa)*(a+j*b)=ca*a-(-sa*b)+j*(ca*b-sa*a)=(a*ca+b*sa)+j*(b*ca-a*sa)
            assign out[ld-1:0]=($signed(in[ld-1:0])*$signed(ca)+$signed(in[ld*2-1:ld])*sa)>>(ld-2);
            assign out[ld*2-1:ld]=($signed(in[ld*2-1:ld])*$signed(ca)-$signed(in[ld-1:0])*sa)>>(ld-2);
        end
    endgenerate
endmodule


module w2cs #(
    parameter n=4,
    parameter i=1,
    parameter ld=8
) (
    output wire signed[ld-1:0]ca,sa
);
    //parameter real pi=3.14159265358979323846;
    //assign ca=$cos(2*pi*i/(1<<n))<<(ld-2);
    //assign sa=$sin(2*pi*i/(1<<n))<<(ld-2);

    //theta=2*pi*i/(1<<n),theta/2*pi=i/(1<<n)
    wire[ld-1:0]a;
    assign a[ld-1 -:n]=i;
    assign a[n-1:0]=0;
    o2cs #(ld)o2cs0(a,ca,sa);
endmodule

module o2cs #(
    parameter ld=8
) (
    input  wire[ld-1:0]a,
    output wire[ld-1:0]ca,
    output wire[ld-1:0]sa
);
    wire[ld-3:0]sa2,ca2;
    wire[ld-3:0]a2,a3;
    assign a2=(a[ld-2]?(0-a[ld-3:0]):a[ld-3:0]); 
    assign sa[ld-1:ld-2]=(|a[ld-3:0])?(a[ld-1]?(2'b11):(2'b00)):(a[ld-2]?(a[ld-1]?2'b11:2'b01):2'b00);
    assign sa[ld-3:0]=(|a[ld-3:0])?(a[ld-1]?(0-sa2):(sa2)):0;
    assign a3=(a[ld-2]?a[ld-3:0]:(0-a[ld-3:0])); 
    assign ca[ld-1:ld-2]=(|a[ld-3:0])?((a[ld-1]^a[ld-2])?2'b11:2'b00):(a[ld-2]?2'b00:(a[ld-1]?2'b11:2'b01));
    assign ca[ld-3:0]=(|a[ld-3:0])?((a[ld-1]^a[ld-2])?(0-ca2):ca2):0;
    o4d2s #(ld-2)o4d2s0(a2,sa2),
                o4d2s1(a3,ca2);
endmodule

module o4d2s #(
    parameter ld=6
) (
    input  wire[ld-1:0]a,
    output wire[ld-1:0]sa
);
    wire  [258:0]pim2;
    assign pim2=259'h6_487e_d511_0b46_11a6_262a_e635_fd84_28a3_f446_4638_51bb_482e_f242_ca50_e4f2_d2c4;
    wire  [255:0]s22_5;//a3,b1
    assign s22_5=256'h61f7_8a9a_baa5_8b46_9885_4f6a_6d73_60c4_dbb1_f60c_17aa_d117_3a5a_515f_0d98_6064;
    wire  [255:0]s45;//a2,b2
    assign s45=256'hb504_f333_f9de_6484_5978_43b1_e802_7a78_4e92_47e2_f4b9_6101_f264_bbb1_4fd7_cabd;
    wire  [255:0]s67_5;//a1,b3
    assign s67_5=256'hec83_5e79_946a_3145_7e5d_271f_a010_f029_be72_9627_936e_e2f5_28a2_8cc3_ab0f_ecdc;

    wire  [255:0]a1;
    assign a1=256'hd883_5e79_946a_3145_7e5d_271f_a010_f029_be72_9627_936e_e2f5_28a2_8cc3_ab0f_ecdc;
    wire  [255:0]a2;
    assign a2=256'h8fff_f333_f9de_6484_5978_43b1_e802_7a78_4e92_47e2_f4b9_6101_f264_bbb1_4fd7_cabd;
    wire  [255:0]a3;
    assign a3=256'h5ff7_8a9a_baa5_8b46_9885_4f6a_6d73_60c4_dbb1_f60c_17aa_d117_3a5a_515f_0d98_6064;
    
    wire  [255:0]b1;
    assign b1=256'h62f7_8a9a_baa5_8b46_9885_4f6a_6d73_60c4_dbb1_f60c_17aa_d117_3a5a_515f_0d98_6064;
    wire  [255:0]b2;
    assign b2=256'hb524_f333_f9de_6484_5978_43b1_e802_7a78_4e92_47e2_f4b9_6101_f264_bbb1_4fd7_cabd;
    wire  [255:0]b3;
    assign b3=256'hec83_5e79_946a_3145_7e5d_271f_a010_f029_be72_9627_936e_e2f5_28a2_8cc3_ab0f_ecdc;
    wire[ld-1:0]sa0,sa1,sa2,sa3;
    wire[ld:0]sa13;
    wire  [257+ld:0]saa;
    wire  [513+ld:0]saa1,saa2,saa3;
    assign saa=a[ld-3:0]*pim2;
    assign saa1=a[ld-3:0]*pim2*a1;
    assign saa2=a[ld-3:0]*pim2*a2;
    assign saa3=a[ld-3:0]*pim2*a3;
    assign sa0=saa[257+ld -:ld];
    assign sa1=saa1[513+ld -:ld]+b1[255 -:ld];
    assign sa2=saa2[513+ld -:ld]+b2[255 -:ld];
    assign sa13=saa3[513+ld -:ld]+b3[255 -:ld];
    assign sa3=sa13[ld]?{ld{1'b1}}:sa13[ld-1:0];
    assign sa=a[ld-1]?(a[ld-2]?sa3:sa2):(a[ld-2]?sa1:sa0);
endmodule
