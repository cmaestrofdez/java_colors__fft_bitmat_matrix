// Copyright (C) 2025 cmf
// 
// This file is part of java_colors__fft_bitmat_matrix.
// 
// java_colors__fft_bitmat_matrix is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// java_colors__fft_bitmat_matrix is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with java_colors__fft_bitmat_matrix.  If not, see <https://www.gnu.org/licenses/>.



package cmf.colors;

import java.util.Arrays;
import java.util.concurrent.Executor;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.TimeUnit;

public class fft{
    static boolean isPowerOf2(int x){
        return (x&(x-1)) == 0 ? true : false;
        
    }
    public static int reverseBits(int a) 
    { 
        a = ((a >>> 1) & 0x55555555) | ((a & 0x55555555) << 1);
        a = ((a >>> 2) & 0x33333333) | ((a & 0x33333333) << 2);
        a = ((a >>> 4) & 0x0F0F0F0F) | ((a & 0x0F0F0F0F) << 4);
        a = ((a >>> 8) & 0x00FF00FF) | ((a & 0x00FF00FF) << 8);
        a = ( a >>> 16             ) | ( a               << 16);
        return a;
    } 
    //https://github.com/apache/commons-math/blob/c13179ef737b8771cc12d2416a230e2b6cafbb05/src/main/java/org/apache/commons/math4/transform/FastFourierTransformer.java#L125
    private static void bitReversalShuffle2(double[] a, double[] b) {
        final int n = a.length;
        assert b.length == n;
        final int halfOfN = n >> 1;

        int j = 0;
        for (int i = 0; i < n; i++) {
            if (i < j) {
                // swap indices i & j
                double temp = a[i];
                a[i] = a[j];
                a[j] = temp;

                temp = b[i];
                b[i] = b[j];
                b[j] = temp;
            }

            int k = halfOfN;
            while (k <= j && k > 0) {
                j -= k;
                k >>= 1;
            }
            j += k;
        }
    }
    public static int reverseBits2(int n, int size)
	{
		int pos = size - 1;	    // maintains shift

		// store reversed bits of n. Initially all bits are set to 0
		int reverse = 0;

		// do till all bits are processed
		while (pos >= 0 && n != 0)
		{
			// if current bit is 1, then set corresponding bit in result
			if ((n & 1) != 0) {
				reverse = reverse | (1 << pos);
			}

			n >>= 1;	// drop current bit (divide by 2)
			pos--;		// decrement shift by 1
		}

		return reverse;
    }
    // void BitReverse(int* idxs, int N, int nButter)
	// {
	// 	unsigned int mask = 0x1;
	// 	for (int j = 0; j < N; j++)
	// 	{
	// 		unsigned int val = 0x0;
	// 		int temp = int(idxs[j]);
	// 		for (int i = 0; i < nButter; i++)
	// 		{
	// 			unsigned int t = (mask & temp);
	// 			val = (val << 1) | t;
	// 			temp = temp >> 1;
	// 		}
	// 		idxs[j] = val;
	// 	}
    // }
    
     static int BitReverse(int idx,  int nButter)
	 {
	 	 int mask = 0x1;
	 	
	 		int val = 0x0;
	 		int temp = idx;
	 		for (int i = 0; i < nButter; i++)
	 		{
	 			 int t = (mask & temp);
	 			val = (val << 1) | t;
	 			temp = temp >> 1;
	 		}
             idx = val;
             return idx;
	
	 }
    static class fft1d_2_CooleyTurkey{
        static class Table{
            double[] ctable ;
            double[] stable ;   
            Table(double[] ct,double[] st ){
                ctable = ct;
                stable = st;

            }
        }
        Table initTable(int nsize){
             double[] ctable = new double[nsize/2];
             double[] stable = new double[nsize/2];
             double dsize = (double)nsize;
             for(int i = 0 ; i < nsize/2;i++){
                 double di = (double)i;
                 ctable[i]=Math.cos(Math.PI*2.0*(di/dsize));
                 stable[i]=Math.sin(Math.PI*2.0*(di/dsize));
             }
             Table t =  new Table(ctable, stable);
             return t;
         }
         public double fre[];
         public  double fim[];
         Table t;
         fft1d_2_CooleyTurkey(){}
         fft1d_2_CooleyTurkey( double fre[],double fim[]){
            if(fre.length != fim.length){
                throw new IllegalArgumentException("re.length != im.length");
            }

            this.fre = fre;
            this.fim = fim;

            this.t = initTable(fim.length);

         }
         void eval(){
            int M = fre.length;
            double Fre[] = new double[M];
            double Fim[]= new double[M];
            for(int size = 2; size < M ; size*=2){
                 int half = size/2;
                 int tableSize =  M / size;
                 for(int i = 0 ; i < M ; i +=size){ // 0,2, 4, 6,8
                    for(int j = i, itable =0  ; j < i + half; j++, itable+=tableSize ){ // {0,1}{2,3},{4,5}
                        double c = t.ctable[itable];
                        double s = t.stable[itable];
                        double rehalf  = fre[i+half];
                        double imhalf  = fim[i+half];
                        double re = fre[i];
                        double im = fim[i];
                        double tmpre =  rehalf*c + imhalf*s;
                        double tmpim =  -rehalf*s + imhalf*c;
                        fre[i+half] = re - tmpre;
                        fim[i+half] = im - tmpre;
                        fre[i] = re + tmpre;
                        fim[i] = im + tmpim;
                    }
                 }

            }

         }

         
        public  static void fftMain() throws Exception{
            double [] fre = new double[]{1,1,1,1,1,1,1,1};
            double [] fim = new double[]{1,1,1,1,1,1,1,1};
            fft.fft1d_2_CooleyTurkey fft2 = new fft.fft1d_2_CooleyTurkey(fre, fim);
            fft2.eval();
             
        }

    }




    static class dft1d_1{
        public double fre[];
        public  double fim[];
        dft1d_1(){}
        dft1d_1( double fre[],double fim[]){
            if(fre.length != fim.length){
                throw new IllegalArgumentException("re.length != im.length");
            }

            this.fre = fre;
            this.fim = fim;
        }
        void eval(){
            int M = fre.length;
             double Fre[] = new double[M];
           double Fim[]= new double[M];
            for(int m = 0 ; m < M; m++){
                double  sumRE = 0;
                double  sumIM = 0;
                double  dm = m;
                double  di =  dm / M;
                double phim = 2.0*Math.PI * di ;
                for(int u = 0; u < M; u++){
                    double re = fre[u];
                    double im = fim[u];
                    double s =  Math.sin(phim);
                    double c =  Math.cos(phim);
                    sumRE+= re *c + im*s;
                    sumIM+= re *c - im*s;

                }
                Fre[m]=sumRE;
                Fim[m]=sumIM;
            }
            

        }
    }
    //file:///C:/Users/cmfdez/Source/Repos/App1/App1/FFT2.h
    static class Fft1d_2intelVersion{
        class IndexCS{
            int  idx0;
            int  idx1;
            double c;
            double s;
            IndexCS(){}
            IndexCS(int idx0,int idx1,double c,double s){
                this.s = s;
                this.c = c;
                this.idx0 = idx0;
                this.idx1 = idx1;
            }
            
        }
        public double fre[];
        public  double fim[];
        IndexCS tableLUT[];
        int M, // width
         N;
        Fft1d_2intelVersion(){}
        Fft1d_2intelVersion( double fre[],double fim[]){
            if(fre.length != fim.length){
                throw new IllegalArgumentException("re.length != im.length");
            }
            this.fre = fre;
            this.fim = fim;
            M = this.fre.length;
            N = this.fim.length;

        }

        IndexCS getButterflyValues( int passIndex,int nstages, int x){
            
            
            // the step size.
            int sectionWidth = 2<<passIndex;
            int halfSectionWidth = sectionWidth / 2;

            int sectionStartOffset = x&~(sectionWidth-1);
            int halfSectionOffset = x&( halfSectionWidth-1);
            int sectionOffset  =  x&(sectionWidth-1);  // k

            int i0 = sectionStartOffset + halfSectionOffset;
            int i1 = sectionStartOffset + halfSectionOffset+halfSectionWidth;
            double dsectionWidth = sectionWidth;
            double c = Math.cos(Math.PI*2.0*sectionOffset/dsectionWidth);
            double s = Math.sin(Math.PI*2.0*sectionOffset/dsectionWidth);
            // the component i from complex number
            s = -s;
            
            
            if (passIndex == 0) {
                i0= BitReverse(i0, nstages);
                i1= BitReverse(i1,  nstages);
            }
            System.out.println(i0+" "+i1 + " " + c + " " +s );
            IndexCS indexCS = new IndexCS(i0, i1, c, s);
            return indexCS;

        }
        void  initButterflyLut2d(int nstages, int dimx, int dimy){
            // 4 :why? idx0, idx1, c, s
             this.tableLUT = new IndexCS[dimx*dimy*nstages];
            for(int istage = 0 ;  istage < nstages; istage++){
               for(int y = 0; y < dimy; y++){
                    for(int x = 0; x < dimx; x++){
                        //getButterflyValues(istage, nstages, x) ;
                        int offset = (istage*dimx*y)+(istage*dimx+x);
                        IndexCS idxs =  getButterflyValues(istage, nstages, x);
                        tableLUT[offset] = new IndexCS();
                        tableLUT[offset].idx0  = idxs.idx0;
                        tableLUT[offset].idx1= idxs.idx1;
                        tableLUT[offset].c= idxs.c;
                        tableLUT[offset].s= idxs.s;

                    }
               }

            }
        }
        void eval(){
            
            double m =   (double)this.M; 
            double dstages =Math.log(m) / Math.log(2.0);
            int nstages = (int)dstages;
            int size = this.M;

              initButterflyLut2d(nstages,size,1);
              double outRe[]=  new  double[this.M];
              double outIm[]=  new  double[this.M];
              double pingARe[]=  new  double[this.M];
              double pingAIm[]=  new  double[this.M];
              double pingBRe[]=  new  double[this.M];
              double pingBIm[]=  new  double[this.M];
              System.arraycopy(this.fre, 0,  pingARe,0,this.fre.length  );
              System.arraycopy(this.fim, 0,  pingAIm,0,this.fim.length  );

              for(int istage = 0 ; istage<nstages; istage++ )
              {
                for(int x=0; x < this.M; x++){
                    // int stageoffset = istage*(this.M-1);
                    
                    int stageoffset = (istage*this.M+x);
                    int i0 =tableLUT[ stageoffset].idx0;
                    int i1 =tableLUT[ stageoffset].idx1;
                    double c =tableLUT[ stageoffset].c;
                    double s =tableLUT[ stageoffset].s;
                    double z0re; 
                    double z0im; 
                    double z1re ;
                    double z1im ;
                    if(istage%2==0){
                        z0re = pingARe[i0];
                        z0im = pingAIm[i0];
                        z1re = pingARe[i1];
                        z1im = pingAIm[i1];
                    }else{
                        z0re = pingBRe[i0];
                        z0im = pingBIm[i0];
                        z1re = pingBRe[i1];
                        z1im = pingBIm[i1];
                    }
                    
                    //dataOut[i].x = z0.x + w.x*z1.x - w.y*z1.y;
                    //dataOut[i].y = z0.y + w.y*z1.x + w.x*z1.y;
                    double resultR=  z0re + (c *z1re-s*z1im );
                    double resultI=  z0im + (s *z1re+c*z1im );
                    
                    if(istage%2==0){
                        pingBRe[x] = resultR;
                        pingBIm[x] = resultI;
                    }else{
                        pingARe[x] = resultR;
                        pingAIm[x] = resultI;
                    }
                    // let`s store the final result in the out put buffer

                    if(istage==nstages-1){
                        outRe[x] = resultR;
                        outIm[x] = resultI;

                    }
                    
                }

              }
              
        }
    }
     
    static class Fft2d_2intelVersionPararell extends Fft2d_2intelVersion{
        
        Fft2d_2intelVersionPararell(){}
        Fft2d_2intelVersionPararell(double fre[],double fim[], int m, int n){
            super(fre, fim, m,n)   ;
        }
        static class ApplyFft1d implements Runnable{
            public double fre[];
            public  double fim[];
            final IndexCS tableLUT[];
            int ibucket;
            int istage;
            int M;
            int N;
            double outRe[]; // shared mem
            double outIm[];// shared mem
            ApplyFft1d(int ibucket, int istage, double freOut[],double fimOut[], double fre[],double fim[], int m ,  IndexCS tableLUT[]){
                
                this.fre = fre;
                this.fim = fim;
                this.tableLUT = tableLUT;
                this.M = m;
                this.ibucket = ibucket;
                this.istage = istage;
                this.outIm = fimOut;
                this.outRe = freOut;
                
                
            }
            @Override
            public void run() {
                //System.out.println("id: " + ibucket +" istage: "+istage);
                int stageoffset = (istage*this.M+ibucket);                
                int i0 =tableLUT[ stageoffset].idx0;
                int i1 =tableLUT[ stageoffset].idx1;
                double c =tableLUT[ stageoffset].c;
                double s =tableLUT[ stageoffset].s;
                double z0re; 
                double z0im; 
                double z1re ;
                double z1im ;
                
                    z0re = this.fre[i0];
                    z0im = this.fim[i0];
                    z1re =this.fre[i1];
                    z1im =  this.fim[i1];

                    double resultR=  z0re + (c *z1re-s*z1im );
                    double resultI=  z0im + (s *z1re+c*z1im );
                    this.outRe[ ibucket] = resultR;
                    this.outIm[ibucket] = resultI;

                

            }
            
        }
        void eval1(int dimSizeX, int iy){
            double outRe[]=  new  double[this.M];
            double outIm[]=  new  double[this.M];
            
            double dstages =Math.log(this.M) / Math.log(2.0);
            int  nstages = (int)dstages; 
            int icurrentline  = dimSizeX*iy;
    
                 
                  
            double pingARe[]=  new  double[this.M];
            double pingAIm[]=  new  double[this.M];
            double pingBRe[]=  new  double[this.M];
            double pingBIm[]=  new  double[this.M];
            System.arraycopy(this.fre, icurrentline,  pingARe,0, dimSizeX  );
            System.arraycopy(this.fim, icurrentline,  pingAIm,0, dimSizeX  );




            ExecutorService exec2 ;
            for(int istage = 0; istage <  nstages ; istage ++ ){
                exec2 =  Executors.newCachedThreadPool(); 
                    
                
                    if(istage==0){
                        for(int i = 0; i < this.M ; i++){
                            exec2.submit(new ApplyFft1d(i,istage , outRe,outIm,  pingARe, pingAIm, this.M, tableLUTX));
                        }
                        exec2.shutdown();
                         // check if this work is done
                         try {
                            exec2.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS);
                          } catch (InterruptedException e) {
                                    System.err.println(e.toString());
                          }

                    }else{
                        double outRe2[]=  new  double[this.M];
                        double outIm2[]=  new  double[this.M];
                        for(int i = 0; i < this.M ; i++){
                            exec2.submit(new ApplyFft1d(i,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUTX));
                        }
                         exec2.shutdown();
                         // check if this work is done ,is a kind of cound lanch barrier o something like that
                         try {
                            exec2.awaitTermination(Long.MAX_VALUE, TimeUnit.NANOSECONDS);
                          } catch (InterruptedException e) {
                                    System.err.println(e.toString());

                          }
                        // in final step don`t need a new copy for posterior work.
                        // save results in a final array
                        if(istage==nstages-1){
                            // it could be store in other buffer array but I have decided save the stuff in the input buffer
                            // this,fre . After that it 
                            System.arraycopy(outRe2, 0,  this.fre ,icurrentline, this.M  );
                            System.arraycopy(outIm2, 0,    this.fim,icurrentline, this.M  );
                        }else{
                            // the output result is ever store in  outRe
                            System.arraycopy(outRe2, 0,  outRe,0, this.M  );
                            System.arraycopy(outIm2, 0,  outIm,0, this.M  );

                        }
                   
                    }
            }
        }
        void eval2d(){
            this.tableLUTX =  initButterflyLut2d(3, this.M);
            
            
            for(int i = 0; i < this.N; i++){
                eval1(this.M, i);        
            }
            transponeBuffer();
            for(int i = 0; i < this.N; i++){
                eval1(this.M, i);        
            }
            transponeBuffer();
            return;
            
        }

    }
    static class Fft1d_2intelVersionPararell extends Fft1d_2intelVersion{
        
        int nstages;
        Fft1d_2intelVersionPararell( double fre[],double fim[], int m ){
           super(fre, fim );
           this.M =  fre.length;
            double dstages =Math.log(m) / Math.log(2.0);
            this. nstages = (int)dstages;
            
            initButterflyLut2d(this.nstages, this.M, 1);    
            
        }
        static class ApplyFft1d implements Runnable{
            public double fre[];
            public  double fim[];
            final IndexCS tableLUT[];
            int ibucket;
            int istage;
            int M;
            int N;
            double outRe[]; // shared mem
            double outIm[];// shared mem
            ApplyFft1d(int ibucket, int istage, double freOut[],double fimOut[], double fre[],double fim[], int m ,  IndexCS tableLUT[]){
                
                this.fre = fre;
                this.fim = fim;
                this.tableLUT = tableLUT;
                this.M = m;
                this.ibucket = ibucket;
                this.istage = istage;
                this.outIm = fimOut;
                this.outRe = freOut;
                
                
            }
            @Override
            public void run() {
                System.out.println("id: " + ibucket +" istage: "+istage);
                int stageoffset = (istage*this.M+ibucket);                
                int i0 =tableLUT[ stageoffset].idx0;
                int i1 =tableLUT[ stageoffset].idx1;
                double c =tableLUT[ stageoffset].c;
                double s =tableLUT[ stageoffset].s;
                double z0re; 
                double z0im; 
                double z1re ;
                double z1im ;
                
                    z0re = this.fre[i0];
                    z0im = this.fim[i0];
                    z1re =this.fre[i1];
                    z1im =  this.fim[i1];

                    double resultR=  z0re + (c *z1re-s*z1im );
                    double resultI=  z0im + (s *z1re+c*z1im );
                    this.outRe[ ibucket] = resultR;
                    this.outIm[ibucket] = resultI;

                

            }
            
        }
        void eval(){
            double outRe[]=  new  double[this.M];
            double outIm[]=  new  double[this.M];


            


            ExecutorService exec2 ;
            for(int istage = 0; istage <  this.nstages ; istage ++ ){
                exec2 =  Executors.newCachedThreadPool(); 
                    
                
                    if(istage==0){
                        for(int i = 0; i < this.M ; i++){
                            exec2.submit(new ApplyFft1d(i,istage , outRe,outIm,  this.fre, this.fim, this.M, tableLUT));
                        }
                        exec2.shutdown();
                        System.out.println("Exc");
                    }else{
                        double outRe2[]=  new  double[this.M];
                        double outIm2[]=  new  double[this.M];
                        for(int i = 0; i < this.M ; i++){
                            exec2.submit(new ApplyFft1d(i,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUT));
                        }
                         exec2.shutdown();
                         // the output result is ever store in  outRe
                         System.arraycopy(outRe2, 0,  outRe,0, this.M  );
                        System.arraycopy(outIm2, 0,  outIm,0, this.M  );
                         System.out.println("Exc");
                         

                    }
                    
                     
            
                    
            

            }


            
             ExecutorService exec =  Executors.newCachedThreadPool(); 
            int istage = 0;
            
            exec.submit(new ApplyFft1d(0,istage , outRe,outIm,  this.fre, this.fim, this.M, tableLUT));
            exec.submit(new ApplyFft1d(1,istage , outRe,outIm,  this.fre, this.fim, this.M, tableLUT));
            exec.submit(new ApplyFft1d(2,istage , outRe,outIm,  this.fre, this.fim, this.M, tableLUT));
            exec.submit(new ApplyFft1d(3,istage , outRe,outIm,  this.fre, this.fim, this.M, tableLUT));
            exec.shutdown();
            exec =  Executors.newCachedThreadPool(); 
             istage = 1;
             double outRe2[]=  new  double[this.M];
            double outIm2[]=  new  double[this.M];
             exec.submit(new ApplyFft1d(0,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUT));
             exec.submit(new ApplyFft1d(1,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUT));
             exec.submit(new ApplyFft1d(2,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUT));
             exec.submit(new ApplyFft1d(3,istage , outRe2,outIm2,  outRe, outIm, this.M, tableLUT));


            //super.eval2d();
            System.out.println("end");
            

        }

    }
    static class IndexCS{
        int  idx0;
        int  idx1;
        double c;
        double s;
        IndexCS(){}
        IndexCS(int idx0,int idx1,double c,double s){
            this.s = s;
            this.c = c;
            this.idx0 = idx0;
            this.idx1 = idx1;
        }
        
    }
    static class Fft2d_2intelVersion{
        
        
        public double fre[];
        public  double fim[];
        IndexCS tableLUTX[];
        IndexCS tableLUTY[];
        int M, // width
         N;
         Fft2d_2intelVersion(){}
         /*
            size m widht
            size n height
         */
         Fft2d_2intelVersion( double fre[],double fim[], int m , int n){
            if(fre.length != fim.length){
              //  throw new IllegalArgumentException("re.length != im.length");
            }
            this.fre = fre;
            this.fim = fim;
            M = m;
            N = n;


        }

        IndexCS getButterflyValues( int passIndex,int nstages, int x){
            
            
            // the step size.
            int sectionWidth = 2<<passIndex;
            int halfSectionWidth = sectionWidth / 2;

            int sectionStartOffset = x&~(sectionWidth-1);
            int halfSectionOffset = x&( halfSectionWidth-1);
            int sectionOffset  =  x&(sectionWidth-1);  // k

            int i0 = sectionStartOffset + halfSectionOffset;
            int i1 = sectionStartOffset + halfSectionOffset+halfSectionWidth;
            double dsectionWidth = sectionWidth;
            double c = Math.cos(Math.PI*2.0*sectionOffset/dsectionWidth);
            double s = Math.sin(Math.PI*2.0*sectionOffset/dsectionWidth);
            // the component i from complex number
            s = -s;
            
            
            if (passIndex == 0) {
                i0= BitReverse(i0, nstages);
                i1= BitReverse(i1,  nstages);
            }
            // System.out.println(i0+" "+i1 + " " + c + " " +s );
            fft.IndexCS indexCS = new fft.IndexCS(i0, i1, c, s);
            return indexCS;

        }
        /**
         
         * it compute table for store indices and coefficients
         * if the dimensions of signal 2d are 
         * 
         * 
         */
        IndexCS []  initButterflyLut2d(int nstages, int dim){
            // 4 :why? idx0, idx1, c, s
             IndexCS [] tableLUT = new IndexCS[dim*nstages];
            for(int istage = 0 ;  istage < nstages; istage++){
               
                    for(int x = 0; x < dim; x++){
                        //getButterflyValues(istage, nstages, x) ;
                        // int offset = (istage*dimx*0)+(istage*dimx+x);
                        int offset = (istage*dim+x);
                        IndexCS idxs =  getButterflyValues(istage, nstages, x);
                        tableLUT[offset] = new IndexCS();
                        tableLUT[offset].idx0  = idxs.idx0;
                        tableLUT[offset].idx1= idxs.idx1;
                        tableLUT[offset].c= idxs.c;
                        tableLUT[offset].s= idxs.s;

                    }
               

            }
            return tableLUT;
        }
        /**
         * 
         * @param dimSizeX
         * @param iy
         * @param nstages
         * @param tableLUT
         * @param orientationDir if the process is in x side or y side
         */
        void eval1dasym(int dimSize, int i, int nstages,  boolean orientationDir){
            if(orientationDir==true){ // x-dir


                int icurrentline  = dimSize*i;                
                double outRe[]=  new  double[this.M];
                double outIm[]=  new  double[this.M];
                double pingARe[]=  new  double[this.M];
                double pingAIm[]=  new  double[this.M];
                double pingBRe[]=  new  double[this.M];
                double pingBIm[]=  new  double[this.M];
                System.arraycopy(this.fre, icurrentline,  pingARe,0, dimSize );
                System.arraycopy(this.fim, icurrentline,  pingAIm,0, dimSize  );
                IndexCS []  tableLUT = this.tableLUTX;
  
  
  
                for(int istage = 0 ; istage<nstages; istage++ )
                {
                  for(int x=0; x < this.M; x++){
                      // int stageoffset = istage*(this.M-1);
                      
                      int stageoffset = (istage*this.M+x);
                      int i0 =tableLUT[ stageoffset].idx0;
                      int i1 =tableLUT[ stageoffset].idx1;
                      double c =tableLUT[ stageoffset].c;
                      double s =tableLUT[ stageoffset].s;
                      double z0re; 
                      double z0im; 
                      double z1re ;
                      double z1im ;
                      if(istage%2==0){
                          z0re = pingARe[i0];
                          z0im = pingAIm[i0];
                          z1re = pingARe[i1];
                          z1im = pingAIm[i1];
                      }else{
                          z0re = pingBRe[i0];
                          z0im = pingBIm[i0];
                          z1re = pingBRe[i1];
                          z1im = pingBIm[i1];
                      }
                      
                      //dataOut[i].x = z0.x + w.x*z1.x - w.y*z1.y;
                      //dataOut[i].y = z0.y + w.y*z1.x + w.x*z1.y;
                      double resultR=  z0re + (c *z1re-s*z1im );
                      double resultI=  z0im + (s *z1re+c*z1im );
                      
                      if(istage%2==0){
                          pingBRe[x] = resultR;
                          pingBIm[x] = resultI;
                      }else{
                          pingARe[x] = resultR;
                          pingAIm[x] = resultI;
                      }
                      // let`s store the final result in the out put buffer
  
                      if(istage==nstages-1){
                          outRe[x] = resultR;
                          outIm[x] = resultI;
  
                      }
                      
                  }
  
                }
  
                System.arraycopy(outRe, 0, this.fre ,icurrentline, dimSize  );
                System.arraycopy(outIm, 0, this.fim ,icurrentline,dimSize  );










 
            }else{ // y-dir
                int icurrentline  = dimSize*i;                
              double outRe[]=  new  double[this.N];
              double outIm[]=  new  double[this.N];
              double pingARe[]=  new  double[this.N];
              double pingAIm[]=  new  double[this.N];
              double pingBRe[]=  new  double[this.N];
              double pingBIm[]=  new  double[this.N];
              System.arraycopy(this.fre, icurrentline,  pingARe,0, dimSize );
              System.arraycopy(this.fim, icurrentline,  pingAIm,0, dimSize  );
              IndexCS []  tableLUT = this.tableLUTY;



              for(int istage = 0 ; istage<nstages; istage++ )
              {
                for(int x=0; x < this.N; x++){
                    // int stageoffset = istage*(this.M-1);
                    
                    int stageoffset = (istage*this.N+x);
                    int i0 =tableLUT[ stageoffset].idx0;
                    int i1 =tableLUT[ stageoffset].idx1;
                    double c =tableLUT[ stageoffset].c;
                    double s =tableLUT[ stageoffset].s;
                    double z0re; 
                    double z0im; 
                    double z1re ;
                    double z1im ;
                    if(istage%2==0){
                        z0re = pingARe[i0];
                        z0im = pingAIm[i0];
                        z1re = pingARe[i1];
                        z1im = pingAIm[i1];
                    }else{
                        z0re = pingBRe[i0];
                        z0im = pingBIm[i0];
                        z1re = pingBRe[i1];
                        z1im = pingBIm[i1];
                    }
                    
                    //dataOut[i].x = z0.x + w.x*z1.x - w.y*z1.y;
                    //dataOut[i].y = z0.y + w.y*z1.x + w.x*z1.y;
                    double resultR=  z0re + (c *z1re-s*z1im );
                    double resultI=  z0im + (s *z1re+c*z1im );
                    
                    if(istage%2==0){
                        pingBRe[x] = resultR;
                        pingBIm[x] = resultI;
                    }else{
                        pingARe[x] = resultR;
                        pingAIm[x] = resultI;
                    }
                    // let`s store the final result in the out put buffer

                    if(istage==nstages-1){
                        outRe[x] = resultR;
                        outIm[x] = resultI;

                    }
                    
                }

              }

              System.arraycopy(outRe, 0, this.fre ,icurrentline, dimSize  );
              System.arraycopy(outIm, 0, this.fim ,icurrentline,dimSize  );
              

            }

        }
        void eval1d(int dimSizeX, int iy, int nstages){
            //compute stages amount
            

            // search the current line coord
            int icurrentline  = dimSizeX*iy;

              //initButterflyLut2d(nstages,size,1);
              double outRe[]=  new  double[this.M];
              double outIm[]=  new  double[this.M];
              double pingARe[]=  new  double[this.M];
              double pingAIm[]=  new  double[this.M];
              double pingBRe[]=  new  double[this.M];
              double pingBIm[]=  new  double[this.M];
              System.arraycopy(this.fre, icurrentline,  pingARe,0, dimSizeX  );
              System.arraycopy(this.fim, icurrentline,  pingAIm,0, dimSizeX  );









            IndexCS []  tableLUT = this.tableLUTX;
              for(int istage = 0 ; istage<nstages; istage++ )
              {
                for(int x=0; x < this.M; x++){
                    // int stageoffset = istage*(this.M-1);
                    
                    int stageoffset = (istage*this.M+x);
                    int i0 =tableLUT[ stageoffset].idx0;
                    int i1 =tableLUT[ stageoffset].idx1;
                    double c =tableLUT[ stageoffset].c;
                    double s =tableLUT[ stageoffset].s;
                    double z0re; 
                    double z0im; 
                    double z1re ;
                    double z1im ;
                    if(istage%2==0){
                        z0re = pingARe[i0];
                        z0im = pingAIm[i0];
                        z1re = pingARe[i1];
                        z1im = pingAIm[i1];
                    }else{
                        z0re = pingBRe[i0];
                        z0im = pingBIm[i0];
                        z1re = pingBRe[i1];
                        z1im = pingBIm[i1];
                    }
                    
                    //dataOut[i].x = z0.x + w.x*z1.x - w.y*z1.y;
                    //dataOut[i].y = z0.y + w.y*z1.x + w.x*z1.y;
                    double resultR=  z0re + (c *z1re-s*z1im );
                    double resultI=  z0im + (s *z1re+c*z1im );
                    
                    if(istage%2==0){
                        pingBRe[x] = resultR;
                        pingBIm[x] = resultI;
                    }else{
                        pingARe[x] = resultR;
                        pingAIm[x] = resultI;
                    }
                    // let`s store the final result in the out put buffer

                    if(istage==nstages-1){
                        outRe[x] = resultR;
                        outIm[x] = resultI;

                    }
                    
                }

              }

              System.arraycopy(outRe, 0, this.fre ,icurrentline, dimSizeX  );
              System.arraycopy(outIm, 0, this.fim ,icurrentline,dimSizeX  );
              
              for (int i = 0; i < this.M; i++) {
                  System.out.printf("%.2f ", outRe[i]);
              }
              System.out.println(" ");
        }
        void transponeBuffer(){
            double tempRe[]=  new  double[this.M*this.N];
            double tempIm[]=  new  double[this.M*this.N];
            for(int y = 0 ; y <this.N; y++){
                for(int x = 0 ; x < this.M; x++){
                    int icoord = this.M* y + x;
                    double d =  this.fre[icoord];
                    int icoordtranspose = this.N* x + y;
                    tempRe[icoordtranspose] = d;
                }

            }

            for(int y = 0 ; y <this.N; y++){
                for(int x = 0 ; x < this.M; x++){
                    int icoord = this.M* y + x;
                    double d =  this.fim[icoord];
                    int icoordtranspose = this.N* x + y;
                    tempIm[icoordtranspose] = d;
                }

            }
            
            System.arraycopy(tempRe, 0, this.fre,0 ,this.M*this.N  );
            System.arraycopy(tempIm, 0, this.fim,0 ,this.M*this.N  );

        }
        void transponeBuffer(int w, int h){
            final int size  = w*h;
            double tempRe[]=  new  double[size];
            double tempIm[]=  new  double[size];
            for(int y = 0 ; y < h; y++){
                for(int x = 0 ; x < w; x++){
                    int icoord = w* y + x;
                    double d =  this.fre[icoord];
                    int icoordtranspose =  h * x + y;
                    tempRe[icoordtranspose] = d;
                }

            }

            for(int y = 0 ; y < h; y++){
                for(int x = 0 ; x < w ; x++){
                    int icoord = w * y + x;
                    double d =  this.fim[icoord];
                    int icoordtranspose =  h*x + y;
                    tempIm[icoordtranspose] = d;
                }

            }
            
            System.arraycopy(tempRe, 0, this.fre,0 ,this.M*this.N  );
            System.arraycopy(tempIm, 0, this.fim,0 ,this.M*this.N  );

        }

        void eval2d(){
            double m =   (double)this.M; 
            double dstages =Math.log(m) / Math.log(2.0);
            int nstages = (int)dstages;
            
            //init table for the x width coeficients
            this.tableLUTX =  initButterflyLut2d(nstages, this.M);
            this.tableLUTY =  initButterflyLut2d(nstages, this.N);

            
            for(int y = 0 ;  y <  this.N; y++){
                eval1d(this.M, y, nstages);
            }
            
            transponeBuffer();
            for(int y =  0 ;  y <  this.M; y++){
                 eval1d(this.N, y, nstages);
            }
            transponeBuffer();
        }










        int computeNStage(int n){
            double m =   (double)n; 
            double dstages =Math.log(m) / Math.log(2.0);
            int nstages = (int)dstages;
            return nstages;

        }


        void eval2dasyym(){
            // double m =   (double)this.M; 
            // double dstages =Math.log(m) / Math.log(2.0);
            // int nstages = (int)dstages;
            int nstagesx =  computeNStage(this.M);
            int nstagesy =  computeNStage(this.N);

            //init table for the x width coeficients
            this.tableLUTX =  initButterflyLut2d(nstagesx, this.M);
            this.tableLUTY =  initButterflyLut2d(nstagesy, this.N);

            
            for(int y = 0 ;  y <  this.N; y++){
                 // eval1d(this.M, y, nstages);
                 eval1dasym(this.M, y, nstagesx, true);
            }
            
            transponeBuffer();
            
            
            for(int y =  0 ;  y <  this.M; y++){
                eval1dasym(this.N, y, nstagesy, false);
                // eval1d(this.M, y, nstages);
            }
            transponeBuffer(2, 4);
        }

        /**
         * 
         *  print current array split in re , im
         */
        void printDebug(){
            System.out.println("re :");
            for (int i = 0; i < this.N; i++) {
                for (int j = 0; j < this.M; j++) {
                    int ii = i*this.M + j;
                    System.out.printf("%.2f ", this.fre[ii]);
                }
                System.out.println(" ");   
            }
            System.out.println(" ");
            System.out.println("im: ");
            for (int i = 0; i < this.N; i++) {
                for (int j = 0; j < this.M; j++) {
                    int ii = i*this.M + j;
                    System.out.printf("%.2f ", this.fim[ii]);
                }
                System.out.println(" ");   
            }
            System.out.println(" ");
        }
    }
        
    public  static void fftMain1() throws Exception{



/**
 * pararell fft using 2d vectors
 */
        double [] fre12d8x8 = new double[]{
            1,2,3,4, 5,6,7,8,
            1,1,1,1, 1,1,1,1,
            1,1,1,1, 1,1,1,1,
            1,1,1,1, 1,1,1,1,
            0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,
            0,0,0,0,0,0,0,0,

        };
        double [] fim12d8x8 = new double[]{
            0,0,0,0, 0,0,0,0,
            0,0,0,0,  0,0,0,0, 
            0,0,0,0, 0,0,0,0, 
            0,0,0,0,0,0,0,0, 

            0,0,0,0,0,0,0,0, 
            0,0,0,0,0,0,0,0, 
            0,0,0,0,0,0,0,0, 
            0,0,0,0,0,0,0,0, 
        
        };
        double [] fre12d = new double[]{
            1,1,1,1, 
            0,0,0,0,
            0,0,0,0, 
            0,0,0,0
        };
        double [] fim12d = new double[]{
            0,0,0,0, 
            0,0,0,0,  
            0,0,0,0, 
            0,0,0,0};

        

        double [] fre1dparall = new double[]{
                1,0,0,0,0,0,0,0,
                1,0,0,0,0,0,0,0,
                
                
           };
            double [] fim1dparall = new double[]{
                0,0,0,0, 0,0,0,0 ,
                0,0,0,0, 0,0,0,0 ,
                
                
            };
            


             
            boolean pararellB = false;
            if( pararellB){
                Fft2d_2intelVersionPararell fft2dparall = new Fft2d_2intelVersionPararell(fre12d8x8, fim12d8x8,8,  8);
                fft2dparall.eval2d();
                Fft2d_2intelVersion fVersion =(Fft2d_2intelVersion) fft2dparall;
                fVersion.printDebug();


                Fft1d_2intelVersionPararell fft1dparall = new Fft1d_2intelVersionPararell(fre1dparall, fim1dparall,8);
                fft1dparall.eval();

                if(true){
                    return;
                }



            }

             
            
    











/**
 * pararell fft using 1d vectors
 */

            
            

        double [] fre = new double[]{
            1,0,0,0,1,0,0,1 
            
        };
        double [] fim = new double[]{
            0,0,0,0, 0,0,0,0 
            
        };
        
        if(false){
            Fft1d_2intelVersionPararell fft1d = new Fft1d_2intelVersionPararell(fre, fim,fre.length);
            fft1d.eval();
            
    
    
    
    
            Fft1d_2intelVersion fft = new Fft1d_2intelVersion(fre, fim);            
            fft.eval();
    
    

        }

       





            double [] fre1 = new double[]{
                1,1,1,1, 
                0,0,0,0,
                
            };
            double [] fim1 = new double[]{
                0,0,0,0, 
                0,0,0,0,  
                };

            
           double [] fre18x8 = new double[]{
                    1,1,1,1,1,1,1,1, 
                    1,0,0,0,0,0,0,0, 
                    
                    0,0,1,0,0,0,0,0,  
                    0,0,0,1,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                };
           double [] fim18x8 = new double[]{
                    0,0,0,0,0,0,0,0,  
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0,   
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                    0,0,0,0,0,0,0,0, 
                };


            Fft2d_2intelVersion fft2d = new Fft2d_2intelVersion(fre1, fim1, 4,2);            
            fft2d.eval2dasyym();

            fft2d.printDebug();
            return;

          
            


            

            
            
        

    }

    public  static void fftMain() throws Exception{

        fft.fftMain1();
        // fft1d_2_CooleyTurkey.fftMain();
    }

}