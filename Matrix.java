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

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.List;

import cmf.colors.Matrix.CholeskyFactorization.CholeskyResult;
//import cmf.colors.Matrix.CholeskyFactorization.JacobiEigenResult;
import cmf.colors.Matrix.Iterative.Krylov;

import java.io.BufferedReader;
import java.lang.Number;

import java.text.MessageFormat;

enum TypeMatrix {
    DENSE, SPARSE
}

class MatBase<T> {
    T[] data;
    int r;
    int c;
    TypeMatrix typeMatrix;

    MatBase() {
    }

    MatBase(T data, int r, int c) {
        this.typeMatrix = TypeMatrix.DENSE;
        Object[] objs = new Object[r * c];
        for (int i = 0; i < r * c; i++) {
            objs[i] = data;
        }
        this.data = (T[]) objs;

        this.r = r;
        this.c = c;

    }

    MatBase(T[] data, int r, int c) {
        this.typeMatrix = TypeMatrix.DENSE;
        this.data = data;
        this.r = r;
        this.c = c;

    }

    MatBase(int r, int c) {
        this.typeMatrix = TypeMatrix.DENSE;
        Object[] objs = new Object[r * c];
        this.data = (T[]) objs;
        this.r = r;
        this.c = c;

    }

    int mapDense(int nrow, int ncol) {
        return this.c * nrow + ncol;
    }

    int mapElement(int nrow, int ncol) {
        if (typeMatrix == TypeMatrix.DENSE) {
            return mapDense(nrow, ncol);
        } else {
            return -1;
        }
    }

    T get(int r, int c) {
        return data[mapElement(r, c)];
    }

    T get(int idx) {
        return data[idx];
    }

    void set(int idx, T v) {
        data[idx] = v;
    }

    void set(int r, int c, T v) {
        data[mapElement(r, c)] = v;
    }

    void print() {
        this.print(5, "");
    }

    void print(String lemma) {
        this.print(5, lemma);
    }

    void print(int ndecimals) {
        this.print(5, "");
    }

    void print(int ndecimals, String lemma) {
        // String msg = MessageFormat.format("{0} world {1}", params);
        Integer.toString(ndecimals);
        String fformat = MessageFormat.format("%.{0}f", ndecimals);
        if (lemma != "") {
            System.out.println(lemma);
        } else {
            System.out.println(" ");
        }

        for (int i = 0; i < this.r; i++) {
            for (int j = 0; j < this.c; j++) {
                System.out.printf(fformat, this.get(i, j));
                System.out.print(" ");

            }
            System.out.println(" ");

        }

    }

    public MatBase<T> zeros() {
        return new MatBase(0.0, r, c);
    }

    public static MatBase<Double> zeros(int r, int c) {
        return new MatBase<Double>(0., r, c);
    }

    public static MatBase<Double> eyes(int r, int c) {
        assert (r == c);

        Object[] m = new Object[r * c];
        for (int i = 0; i < r; i++) {
            for (int j = 0; j < c; j++) {
                int idx = r * j + i;
                if (i == j) {
                    m[idx] = 1;
                } else {
                    m[idx] = 0;
                }

            }
        }

        return new MatBase<Double>((Double[]) m, r, c);

    }

    public static MatBase<Double> ones(int r, int c) {

        return new MatBase<Double>(1.0, r, c);

    }

    public static Double dot(final MatBase<Double> Ac, final MatBase<Double> Bc) {
        boolean b = Ac.r == Bc.r;
        double res = 0;
        for (int i = 0; i < Ac.r; i++) {
            Double d1 = Ac.get(0, i);
            Double d2 = Bc.get(i, 0);
            res += d1 * d2;
        }
        return res;
    }

    double norm2() {

        return 0;
    }

    MatBase<T> add(final MatBase<T> m) {

        MatBase<T> r = new MatBase<T>(this.r, this.c);

        for (int i = 0; i < this.r * this.c; i++) {
            Double d = (Double) this.data[i] + (Double) m.data[i];

            r.data[i] = (T) d;
        }
        return r;

    }

    void add(double v) {
    }

    void mult(Double v) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {
            Double d = ((Double) this.data[i]) * v;
            ;
            this.data[i] = (T) d;

        }

    }

    void div(double v) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {
            Double d = ((Double) this.data[i]) / v;
            ;
            this.data[i] = (T) d;
        }
    }

    void sub(final MatBase<T> m) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {

            Double d = (Double) this.data[i] - (Double) m.data[i];
            this.data[i] = (T) d;
        }
    }

    MatBase<T> cloneMatrix() {
        MatBase<T> newCloneMatrix = new MatBase<T>(this.data, this.r, this.c);
        ;
        return newCloneMatrix;

    }

    MatBase<T> getColumn(int ncolumn) {
        Double[] mraw = new Double[this.r];
        for (int i = 0; i < this.r; i++) {
            mraw[i] = (Double) this.get(i, ncolumn);
        }
        return new MatBase<T>((T[]) mraw, this.r, 1);
    }

}

class MatDouble extends MatBase<Double> {
    MatDouble(Double data, int r, int c) {
        super(data, r, c);
    }

    MatDouble(int r, int c) {
        super(r, c);
    }

    MatDouble(Double[] data, int r, int c) {
        super(data, r, c);
    }

    public MatDouble zeros() {
        return new MatDouble(0.0, r, c);
    }

    public void zero() {
        for (int i = 0; i < this.c * this.r; i++) {
            this.set(i, 0.0);
        }
    }

    MatDouble getColumn(int ncolumn) {
        Double[] mraw = new Double[this.r];
        for (int i = 0; i < this.r; i++) {
            mraw[i] = (Double) this.get(i, ncolumn);
        }
        return new MatDouble(mraw, this.r, 1);
    }

    void setColumn(int ncolumn, MatDouble column) {
        for (int ic = 0; ic < column.r; ic++) {
            Double di = column.get(ic, 0);
            set(ic, ncolumn, di);
        }

    }

    MatDouble getRow(int irow) {

        Double[] mraw = new Double[this.c];
        for (int i = 0; i < this.c; i++) {
            mraw[i] = (Double) this.get(irow, i);
        }
        return new MatDouble(mraw, 1, this.r);
    }

    MatDouble getRow(int irow, int istart, int iend) {
        int rsize = iend - istart;
        Double[] mraw = new Double[rsize];
        for (int i = istart; i < iend; i++) {
            int newi = i - istart;
            mraw[newi] = (Double) this.get(irow, i);
        }
        return new MatDouble(mraw, 1, rsize);
    }

    MatDouble cloneMatrix() {
        MatDouble newCloneMatrix = new MatDouble(this.data, this.r, this.c);
        ;
        return newCloneMatrix;

    }

    MatDouble t() {
        MatDouble newMat = new MatDouble(this.c, this.r);
        for (int i = 0; i < this.r; i++) {
            for (int j = 0; j < this.c; j++) {
                Double aij = this.get(i, j);
                newMat.set(j, i, aij);

            }
        }
        return newMat;

    };

    MatDouble getSubMatr(int startcolumn, int endcolumn, int startrow, int endrow) {

        // this.print();
        int sizeColumn = endcolumn - startcolumn;
        int sizeRow = endrow - startrow;
        MatDouble newMat = new MatDouble(sizeRow, sizeColumn);
        for (int r = startrow; r < endrow; r++) {
            for (int c = startcolumn; c < endcolumn; c++) {
                int currentr = r - startrow;
                int currentcolumn = c - startcolumn;
                double d = this.get(r, c);
                newMat.set(currentr, currentcolumn, d);
                // newMat.print();

            }
        }

        return newMat;

    }

}

// Copy-Item -Path ".\pdf\" -Destination
// "G:\codes\repos\java_test_1\jmg\src\main\java\jm\micode"
// mkdir G:\codes\repos\java_test_1\jmg\src\main\java\jm\micode\curve

class Mat<Double> {
    TypeMatrix typeMatrix;
    double[] data;
    int r;
    int c;

    Mat() {
    }

    Mat(double[] data) {
        this.typeMatrix = TypeMatrix.DENSE;
        data = data;
    }

    Mat(double[] data, int r, int c) {
        this.typeMatrix = TypeMatrix.DENSE;
        this.data = data;
        this.r = r;
        this.c = c;

    }

    Mat(int r, int c) {
        this.c = c;
        this.r = r;
        this.typeMatrix = TypeMatrix.DENSE;
        this.data = new double[this.r * this.c];

    }

    Mat(String ss) {

        String[] dadad = ss.split(";");
        int nrows = dadad.length;
        for (String cad : dadad) {
            String[] cadaa = cad.split(" ");
            List<String> srrr = new ArrayList<String>();
            int ncolss = cadaa.length;
            for (String ssn : cadaa) {

                if (!ssn.isEmpty()) {
                    srrr.add(ssn);
                }

            }

            // int ncolumns =srrr.size();
            // Double [] ddoubles=new Double[ncolumns];
            // for(int i = 0 ; i< ncolumns ; i++ ) {
            // double ddnew = Double.valueOf(srrr.get(i));
            // ddoubles[i] = ddnew;
            //
        }

    }

    Mat cloneMatrix() {
        Mat newCloneMatrix = new Mat(this.data, this.r, this.c);
        ;

        return newCloneMatrix;
    }

    Mat cloneDeepMatrix() {
        Mat newCloneMatrix = new Mat(this.r, this.c);
        ;
        for (int i = 0; i < this.data.length; i++) {
            double d = (double) (this.data[i]);
            newCloneMatrix.data[i] = d;

        }
        return newCloneMatrix;
    }

    /**
     * permute this matrx and return a new matrix with
     * the rows in the new postion indicated by the permutation index array
     * ex:
     * sigma[0] = 0; the matrix doesn`t change
     * * sigma[1] = 1;
     * but
     * * sigma[0] = 1;
     * * sigma[1] = 0;
     * the new matrix has new rows...blaba
     * 
     * the permutation index must have the same row entries
     * that the original matrix
     * loop over the permutation and detect some change
     * 
     */

    Mat permuteByRow(Vector2i orgDest) {
        Mat matPermuted = this.cloneMatrix();
        boolean lastPermuter = false;

        lastPermuter = true;
        // we have work!
        int roworigin = orgDest.x;
        int rowchange = orgDest.y;
        Mat auxiliarRow = new Mat(1, this.c);
        // translate and copy
        for (int ii = 0; ii < this.c; ii++) {
            double dd = this.get(roworigin, ii);
            double cpyRowi = this.get(rowchange, ii);
            auxiliarRow.set(0, ii, cpyRowi);
            matPermuted.set(rowchange, ii, dd);
        }
        matPermuted.print();
        for (int ii = 0; ii < this.c; ii++) {
            double v = auxiliarRow.get(0, ii);
            matPermuted.set(roworigin, ii, v);
            matPermuted.print();
        }
        return matPermuted;
    }

    Mat permuteByRows(Vector2i orgDest[]) {
        Mat matPermuted = this.cloneMatrix();
        for (int i = 0; i < orgDest.length; i++) {
            Vector2i per = orgDest[i];
            matPermuted = matPermuted.permuteByRow(per);
        }
        return matPermuted;
    }

    Mat permuteByColumn(Vector2i orgDest) {
        Mat matPermuted = this.cloneMatrix();
        boolean lastPermuter = false;

        lastPermuter = true;
        // we have work!
        int columnorigin = orgDest.x;
        int columnchange = orgDest.y;
        Mat auxiliarRow = new Mat(1, this.c);
        // translate and copy
        for (int ii = 0; ii < this.r; ii++) {
            double dd = this.get(ii, columnorigin);
            double cpyRowi = this.get(ii, columnchange);
            auxiliarRow.set(0, ii, cpyRowi);
            matPermuted.set(ii, columnchange, dd);
        }
        // this.print();
        // matPermuted.print();
        for (int ii = 0; ii < this.r; ii++) {
            double v = auxiliarRow.get(0, ii);
            matPermuted.set(ii, columnorigin, v);
            // matPermuted.print();
        }
        return matPermuted;
    }

    Mat permuteByColumns(Vector2i orgDest[]) {
        Mat matPermuted = this.cloneMatrix();
        for (int i = 0; i < orgDest.length; i++) {
            Vector2i per = orgDest[i];
            matPermuted = matPermuted.permuteByColumn(per);
        }
        return matPermuted;

    }

    Mat permuteByColumns(Integer[] orglist) {
        ArrayList<Vector2i> list = new ArrayList<>();
        for (int ic = 0; ic < this.c; ic++) {
            list.add(new Vector2i(ic, (int) orglist[ic]));
        }
        Mat resMat = this.cloneMatrix();
        for (int ic = 0; ic < this.c; ic++) {

            Vector2i v = list.get(ic);
            resMat = resMat.permuteByColumn(v);

        }
        return resMat;

    }

    // compara los elemtenos del vector y retorna el indice
    // en order descendente
    // lo usi en svd
    /*
     * 
     * // String[] countries = { "France", "Spain", ... };
     * //ArrayIndexComparator comparator = new ArrayIndexComparator(countries);
     * //Integer[] indexes = comparator.createIndexArray();
     * //Arrays.sort(indexes, comparator);
     */
    Integer[] compare() {
        assert (c == 1 || r == 1);
        // this.data[];

        Matrix.IndexComparator ic = new Matrix.IndexComparator(this);

        Integer[] inarr = ic.createIndexArray();
        Arrays.sort(inarr, ic);
        return inarr;
    }

    int maxElementColumn(int nColumnSearh) {
        double elementMax = Long.MIN_VALUE;
        int nrowMax = 0;

        for (int i = 0; i < this.r; i++) {

            double tempelementMax = this.get(i, nColumnSearh);

            if (tempelementMax > elementMax) {
                nrowMax = i;
            }
            elementMax = Math.max(tempelementMax, elementMax);

        }
        return nrowMax;
    }

    Mat sortVector() {
        assert (this.c == 1 || this.r == 1);
        List<Double> list = new ArrayList<Double>();

        for (int i = 0; i < this.data.length; i++) {

            // list.add();
            ;
        }

        Collections.sort(list, Collections.reverseOrder());
        // Arrays.sort(datacpy,Collections.reverseOrder());
        return new Mat(this.data, this.r, this.c);

    }

    // return 2 ints vec2i(irow, icol)
    Vector2i maxElementSubMatrix(int nrowstart, int ncolstart, int nrowend, int ncolend) {
        // minimum check!
        assert (nrowstart < nrowend && ncolstart < ncolend);
        double elementMax = Long.MIN_VALUE;

        int nrowMax = 0;
        int ncolMax = 0;
        for (int i = nrowstart; i < nrowend; i++) {
            for (int j = ncolstart; j < ncolend; j++) {
                double tempelementMax = this.get(i, j);
                // System.out.print(" "+tempelementMax);
                if (tempelementMax > elementMax) {
                    nrowMax = i;
                    ncolMax = j;
                }
                elementMax = Math.max(tempelementMax, elementMax);
            }
            // System.out.println(" ");
        }

        return new Vector2i(nrowMax, ncolMax);
    }

    enum Idx_ACCESS {
        COLUMN_END,
        COLUMN_START,
        ROW_END,
        ROW_START,
    }

    Vector2i maxElementSubMatrix(int nrowstart, int ncolstart, Idx_ACCESS idxStart, Idx_ACCESS idxEnd) {

        return new Vector2i(0, 0);
    }

    int mapDense(int nrow, int ncol) {
        return this.c * nrow + ncol;
    }

    int mapElement(int nrow, int ncol) {
        if (typeMatrix == TypeMatrix.DENSE) {
            return mapDense(nrow, ncol);
        } else {
            return -1;
        }
    }

    public Mat zeros() {
        double[] m = new double[this.r * this.c];

        for (int idx = 0; idx < this.r * this.c; idx++) {
            m[idx] = 0;
        }

        return new Mat(m, r, c);
    }

    public static Mat zeros(int r, int c) {
        double[] m = new double[r * c];

        return new Mat(m, r, c);
    }

    public static Mat eyes(int r, int c) {
        assert (r == c);
        double[] m = new double[r * c];
        for (int i = 0; i < r; i++) {
            for (int j = 0; j < c; j++) {
                int idx = r * j + i;
                if (i == j) {
                    m[idx] = 1;
                } else {
                    m[idx] = 0;
                }

            }
        }
        return new Mat(m, r, c);

    }

    public static Mat ones(int r, int c) {
        double[] m = new double[r * c];
        for (int i = 0; i < r * c; i++) {
            m[i] = 1.0;
        }
        return new Mat(m, r, c);

    }

    public static Mat rand(int r, int c) {
        return null;
    }

    public static double dot(final Mat Ac, final Mat Bc) {
        boolean b = Ac.r == Bc.r;
        double res = 0;
        for (int i = 0; i < Ac.r; i++) {
            double d1 = Ac.get(0, i);
            double d2 = Bc.get(i, 0);
            res += d1 * d2;
        }
        return res;
    }

    public static Mat subs(final Mat vAc, final Mat vBc) {
        boolean b = vAc.r == vBc.r;
        boolean b2 = vAc.c == vBc.c;
        assert (b);
        assert (b2);
        Mat r = new Mat(vAc.r, vAc.c);

        for (int i = 0; i < vAc.r; i++) {
            for (int ic = 0; ic < vAc.c; ic++) {
                double d1 = vAc.get(i, ic);
                double d2 = vBc.get(i, ic);
                r.set(i, ic, d1 - d2);
            }

        }
        return r;
    }

    public static Mat add(final Mat vAc, final Mat vBc) {
        boolean b = (vAc.r == vBc.r && vAc.c == vBc.c);
        Mat r = new Mat(vAc.r, vAc.c);

        for (int i = 0; i < vAc.r * vAc.c; i++) {
            double d1 = vAc.data[i];
            double d2 = vBc.data[i];
            r.data[i] = d1 + d2;

        }
        return r;
    }

    public static Mat abs(final Mat vAc) {

        Mat r = new Mat(vAc.r, vAc.c);

        for (int i = 0; i < vAc.r * vAc.c; i++) {
            double d1 = vAc.data[i];

            r.data[i] = Math.abs(d1);

        }
        return r;
    }

    int length() {
        return Math.max(this.c, this.r);

    }

    double norm2() {

        return 0;
    }

    // with the same dimension return mult matrix
    Mat mmul(Mat mat) {
        return null;
    };

    // return transpose real matrix
    Mat t() {
        Mat newMat = new Mat(this.c, this.r);
        for (int i = 0; i < this.r; i++) {
            for (int j = 0; j < this.c; j++) {
                double aij = this.get(i, j);
                newMat.set(j, i, aij);

            }
        }
        return newMat;

    };

    void set(int r, int c, double v) {
        data[mapElement(r, c)] = v;

    }

    double get(int idx) {
        return data[idx];
    }

    double get(int r, int c) {
        return data[mapElement(r, c)];
    }

    Mat getRow(int nrow) {
        // this.r;
        // Mat m = new Mat(1,this.r);
        double[] mraw = new double[this.c];
        for (int i = 0; i < this.c; i++) {
            mraw[i] = this.get(nrow, i);
        }

        return new Mat(mraw, this.c, 1);

    }

    Mat getColumn(int ncolumn) {
        double[] mraw = new double[this.r];
        for (int i = 0; i < this.r; i++) {
            mraw[i] = this.get(i, ncolumn);
        }
        return new Mat(mraw, this.r, 1);
    }

    Mat getColumnFromNToM(int ncolumn, int n, int m) {
        int size = m - n;
        double[] mraw = new double[size];
        for (int i = n; i < m; i++) {
            int dif = i - n;
            mraw[dif] = this.get(i, ncolumn);
        }
        return new Mat(mraw, size, 1);
    }

    Mat getRowFromNToM(int irow, int n, int m) {
        int size = m - n;
        double[] mraw = new double[size];
        for (int i = n; i < m; i++) {
            int dif = i - n;
            mraw[dif] = this.get(irow, i);
        }
        return new Mat(mraw, 1, size);
    }

    void setColumn(int ncolumn, Mat cmat) {
        int rr = cmat.r;
        for (int i = 0; i < rr; i++) {
            double d = cmat.get(i, 0);
            this.set(i, ncolumn, d);
        }
        // return new Mat(mraw, 1, this.r);
    }

    Mat getSubMatr(int startcolumn, int endcolumn, int startrow, int endrow) {

        // this.print();
        int sizeColumn = endcolumn - startcolumn;
        int sizeRow = endrow - startrow;
        Mat newMat = new Mat(sizeRow, sizeColumn);
        for (int r = startrow; r < endrow; r++) {
            for (int c = startcolumn; c < endcolumn; c++) {
                int currentr = r - startrow;
                int currentcolumn = c - startcolumn;
                double d = this.get(r, c);
                newMat.set(currentr, currentcolumn, d);
                // newMat.print();

            }
        }

        return newMat;

    }

    void mergeMat(final int fromi, final int fromj, final int toi, final int toj, final Mat Amn) {

        for (int ii = fromi; ii < this.r; ii++) {

            for (int jj = fromj; jj < this.c; jj++) {
                int jr = jj - fromj;
                int ic = ii - fromi;

                double d = Amn.get(jr, ic);
                this.set(jj, ii, d);

            }
        }

    }

    void mergeMat2(final int fromi, final int fromj, final int toi, final int toj, final Mat Amn) {

        for (int ii = fromi; ii < toi; ii++) {

            for (int jj = fromj; jj < toj; jj++) {
                int jr = jj - fromj;
                int ic = ii - fromi;

                double d = Amn.get(jr, ic);
                this.set(jj, ii, d);

            }
        }

    }

    void updateColumnVector(final int icolumn, final int fromStartRow, final int fromEndRow, final Mat v) {

        for (int jj = fromStartRow; jj < fromEndRow; jj++) {
            int jr = jj - fromStartRow;
            double d = v.get(0, jr);
            this.set(jj, icolumn, d);

        }

    }

    void updateRowVector(final int irow, final int fromStartRow, final int fromEndRow, final Mat v) {

        for (int jj = fromStartRow; jj < fromEndRow; jj++) {
            int jr = jj - fromStartRow;
            double d = v.get(jr, 0);
            this.set(irow, jj, d);

        }

    }

    void triu() {

    }

    Mat triu(int n) {
        Mat mat = this.zeros();
        for (int j = 0; j < this.r; j++) {
            for (int i = j + 1 + n; i < this.c; i++) {
                // System.out.println(" " + j+ " "+ i);
                double d = this.get(j, i);
                mat.set(j, i, d);
            }
        }
        return mat;
    }

    Mat tril(int n) {
        Mat mat = this.zeros();
        for (int j = 0; j < this.r; j++) {
            for (int i = 0; i < j + 1 + n; i++) {
                // System.out.println(" " + j+ " "+ i);
                double d = this.get(j, i);
                mat.set(j, i, d);
            }
        }
        return mat;
    }

    Mat tril() {

        return tril(0);

    }

    Mat tril(Mat m) {
        return null;
    }

    void neg() {
    }

    void recpr() {
    }

    void ceil() {
    }

    void floor() {
    }

    void round() {
    }

    Mat add(final Mat m) {

        Mat r = new Mat(this.r, this.c);

        for (int i = 0; i < this.r * this.c; i++) {
            double d = this.data[i] + m.data[i];
            r.data[i] = d;
        }
        return r;

    }

    void add(double v) {
    }

    void mult(double v) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {
            this.data[i] *= v;
        }

    }

    void div(double v) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {
            this.data[i] /= v;
        }
    }

    void sub(final Mat m) {
        int size = this.c * this.r;
        for (int i = 0; i < size; i++) {
            this.data[i] = this.data[i] - m.data[i];
        }
    }

    void sub(double m) {
    }

    void sumOverRows() {
    }

    void sumOverColumns() {
    }

    Mat row() {
        return null;
    }

    Mat rows(int startrow, int endrow) {
        return null;
    }

    Mat columns(int startcolumn, int endcolumn) {
        return null;
    }

    void print() {
        System.out.println(" ");
        for (int i = 0; i < this.r; i++) {
            for (int j = 0; j < this.c; j++) {
                System.out.printf(" %.5f", this.get(i, j));
                System.out.print(" ");
            }
            System.out.println(" ");

        }

    }

    public static Mat multMatrixRightVector(final Mat A, final Mat v) {
        assert (A.c == v.r);
        Mat newv = new Mat(A.r, 1);
        for (int ir = 0; ir < A.r; ir++) {
            double acc = 0;

            for (int ic = 0; ic < A.c; ic++) {
                double aij = A.get(ir, ic);
                double vi = v.get(ic, 0);
                double r = aij * vi;
                // uff
                acc += r;

            }
            newv.set(ir, 0, acc);
        }

        return newv;
    }

    public static Mat multVectorLeftByMatrix(final Mat v, final Mat A) {
        assert (A.r == v.c);
        Mat newv = new Mat(A.c, 1);

        for (int icolsmat = 0; icolsmat < A.c; icolsmat++) {
            Mat colA = A.getColumn(icolsmat);
            // colA.print();
            double res = 0;
            for (int ir = 0; ir < A.r; ir++) {
                double dv = v.get(0, ir);
                double da = colA.get(ir, 0);
                // System.out.println(da + " " + dv);
                res += dv * da;
            }
            newv.set(0, icolsmat, res);
        }
        // newv.print();
        return newv;
    }

    public static Mat outerProduct(Mat a, Mat b) {
        assert (a.r == b.c);
        assert (a.c == b.r);
        Mat res = new Mat(a.r, b.c);
        res = res.zeros();
        for (int ires = 0; ires < res.c; ires++) {
            for (int jres = 0; jres < res.r; jres++) {
                double da = a.get(jres, 0);
                double dv = b.get(0, ires);
                // System.out.println(da + " " + dv);
                double resd = da * dv;
                res.set(jres, ires, resd);

            }

        }

        return res;

    }

    public static MatDouble outerProduct(MatDouble a, MatDouble b) {
        assert (a.r == b.c);
        assert (a.c == b.r);
        MatDouble res = new MatDouble(a.r, b.c);
        res.zero();
        for (int ires = 0; ires < res.c; ires++) {
            for (int jres = 0; jres < res.r; jres++) {
                double da = a.get(jres, 0);
                double dv = b.get(0, ires);
                // System.out.println(da + " " + dv);
                double resd = da * dv;
                res.set(jres, ires, resd);

            }

        }

        return res;

    }

}

public class Matrix {

    public static Mat fckorder(Mat mm) {

        List<Double> list = new ArrayList<Double>();

        for (int i = 0; i < mm.data.length; i++) {

            list.add(new Double(mm.data[i]));

        }
        Collections.sort(list, Collections.reverseOrder());
        double[] mmd = new double[list.size()];
        for (int i = 0; i < list.size(); i++) {
            double d = (double) list.get(i);
            mmd[i] = d;
        }
        Mat mat = new Mat(mmd, mm.r, mm.c);
        return mat;

    }

    // compara los valoeres double del vector.
    // retorna los indices,,, no toca el valor
    // https://stackoverflow.com/questions/4859261/get-the-indices-of-an-array-after-sorting
    // uso:
    // String[] countries = { "France", "Spain", ... };
    // ArrayIndexComparator comparator = new ArrayIndexComparator(countries);
    // Integer[] indexes = comparator.createIndexArray();
    // Arrays.sort(indexes, comparator);
    static class IndexComparator implements Comparator<Integer> {
        Mat v;

        IndexComparator(Mat v) {
            this.v = v;
        }

        Integer[] createIndexArray() {
            Integer[] idxs = new Integer[this.v.data.length];
            for (int i = 0; i < idxs.length; i++) {
                idxs[i] = i;
            }
            return idxs;

        }

        // +tengo que probar esto usando una matrix simple
        // +despues tengo que usarlo en el jacbi sbd
        // +dcompara con matlab
        // +depues usar permute
        // +quizzas https://github.com/zlliang/jacobi-svd permita una accelaracion usado
        // qr o jacobi_svd

        @Override
        public int compare(Integer o1, Integer o2) {
            Double i0 = new Double(this.v.data[o1]);
            Double i1 = new Double(this.v.data[o2]);
            return 1;// i0.compareTo(i1) ;
        }

    }

    static class Pair implements Comparable<Pair> {
        public final int index;
        public final Double value;

        public Pair(int index, Double value) {
            this.index = index;
            this.value = value;
        }

        @Override
        public int compareTo(Pair other) {
            // multiplied to -1 as the author need descending sort order
            return -1 * Double.valueOf(this.value).compareTo(other.value);
        }
    }

    static Pair[] descendOrderPair(final Mat C) {
        // methos needs vector matrix
        assert (C.c == 1 || C.r == 1);
        // store prepare the matrix
        Pair[] sortpairs = new Pair[C.data.length];
        for (int i = 0; i < C.data.length; i++) {
            Pair pi = new Pair(i, new Double(C.data[i]));
            sortpairs[i] = pi;
        }
        Arrays.sort(sortpairs);

        return sortpairs;

    }

    static Mat descendOrder1(final Mat C) {
        Pair[] ps = descendOrderPair(C);
        Mat newC = C.cloneMatrix();
        newC = newC.zeros();
        // and fill the copy with order pairs.
        for (int i = 0; i < C.data.length; i++) {
            newC.data[i] = ps[i].value;
        }
        return newC;

    }

    static Mat orderColumnMatByIdx(final Mat A, Pair[] idxpair) {

        Mat newA = A.cloneMatrix().zeros();
        for (int i = 0; i < idxpair.length; i++) {
            Mat cmat = A.getColumn(idxpair[i].index);
            newA.setColumn(i, cmat);
        }
        return newA;

    }

    static void TEST_orderColumnMatByIdx() {
        String ss =

                "3     4     1     7   ;" +
                        "3     4     1     7   ;" +
                        "3     4     1     7   ;" +
                        "3     4     1     7   ;";

        clearConsole();

        Mat A = Matrix.createMatrixFromString(ss);
        A = A.t();
        A.print();

        Mat D = Matrix.diag_vector(A);
        D.print();
        Pair[] idxbp = descendOrderPair(D);
        Mat newA = orderColumnMatByIdx(A.t(), idxbp);

        newA.print();
        clearConsole();

        Mat newC = Matrix.AxB(newA, newA);
        newC.print();

    }

    static void MAIN_IdxComp() {
        // Mat b = new Mat(new double[]{
        // 0.4435,0.7515,0.9094,0.3733,0.1163,

        // },5, 1);

        // b= b.t();
        // b.print();

        // Pair[] idxbp = descendOrderPair(b);
        // Mat newb = orderColumnMatByIdx(b, idxbp);
        // newb.print();

        TEST_orderColumnMatByIdx();

        return;

    }

    /*
     * String ss =
     * "2     2     2     2     2 ;"+
     * "2     2     0     0     0;"+
     * "2     0     1     0     0;"+
     * "2     0     0     1     0;"+
     * "2     0     0     0     1;";
     */
    static Mat createMatrixFromString(String matrixStringValues) {

        // Mat newMatFIle = new Mat(matrixStringValues);

        String[] dadad = matrixStringValues.split(";");
        int nrows = dadad.length;
        int ncolumns = -1;
        List<Double> datamatrix = new ArrayList<Double>();
        for (String cad : dadad) {
            String[] cadaa = cad.split(" ");
            List<String> srrr = new ArrayList<String>();
            int ncolss = cadaa.length;
            for (String ssn : cadaa) {

                if (!ssn.isEmpty()) {
                    srrr.add(ssn);
                }
            }
            if (ncolumns != -1) {
                if (ncolumns != srrr.size()) {
                    System.err.println("no ok dimension doesn`t  agree");
                }
            }
            ncolumns = srrr.size();
            Double[] ddoubles = new Double[ncolumns];
            for (int i = 0; i < ncolumns; i++) {
                double ddnew = Double.valueOf(srrr.get(i));
                datamatrix.add(ddnew);
                ddoubles[i] = ddnew;
            }
        }
        double[] ddatamatrix = datamatrix.stream().mapToDouble(Double::doubleValue).toArray();
        Mat newMatF = new Mat(ddatamatrix, nrows, ncolumns);
        return newMatF;
    }

    public static MatDouble subs(final MatDouble vAc, final MatDouble vBc) {
        boolean b = vAc.r == vBc.r;
        boolean b2 = vAc.c == vBc.c;
        assert (b);
        assert (b2);
        MatDouble r = new MatDouble(vAc.r, vAc.c);

        for (int i = 0; i < vAc.r; i++) {
            for (int ic = 0; ic < vAc.c; ic++) {
                Double d1 = vAc.get(i, ic);
                Double d2 = vBc.get(i, ic);
                r.set(i, ic, d1 - d2);
            }

        }
        return r;
    }

    static MatDouble createMatrixDoubleFromString(String matrixStringValues) {

        // Mat newMatFIle = new Mat(matrixStringValues);

        String[] dadad = matrixStringValues.split(";");
        int nrows = dadad.length;
        int ncolumns = -1;
        List<Double> datamatrix = new ArrayList<Double>();
        for (String cad : dadad) {
            String[] cadaa = cad.split(" ");
            List<String> srrr = new ArrayList<String>();
            int ncolss = cadaa.length;
            for (String ssn : cadaa) {

                if (!ssn.isEmpty()) {
                    srrr.add(ssn);
                }
            }
            if (ncolumns != -1) {
                if (ncolumns != srrr.size()) {
                    System.err.println("no ok dimension doesn`t  agree");
                }
            }
            ncolumns = srrr.size();
            Double[] ddoubles = new Double[ncolumns];
            for (int i = 0; i < ncolumns; i++) {
                Double ddnew = Double.valueOf(srrr.get(i));
                datamatrix.add(ddnew);
                ddoubles[i] = ddnew;
            }
        }
        double[] ddatamatrix = datamatrix.stream().mapToDouble(Double::doubleValue).toArray();
        Double[] newData = new Double[ddatamatrix.length];
        for (int i = 0; i < ddatamatrix.length; i++) {
            Double d = (Double) ddatamatrix[i];
            newData[i] = d;
        }
        MatDouble newMatF = new MatDouble(newData, nrows, ncolumns);
        return newMatF;
    }

    public static MatDouble outerProduct(MatDouble a, MatDouble b) {
        assert (a.r == b.c);
        assert (a.c == b.r);
        MatDouble res = new MatDouble(a.r, b.c);
        res.zero();
        for (int ires = 0; ires < res.c; ires++) {
            for (int jres = 0; jres < res.r; jres++) {
                Double da = a.get(jres, 0);
                Double dv = b.get(0, ires);
                // System.out.println(da + " " + dv);
                Double resd = da * dv;
                res.set(jres, ires, resd);

            }

        }

        return res;

    }

    enum NORM {
        Frobenius,
        l1,
        l2,
        Infinity
    };

    static Mat Axmult(final Mat A, final Mat x) {
        Mat res = x.cloneMatrix().zeros();
        for (int ir = 0; ir < A.r; ir++) {
            double rx = 0;
            for (int ic = 0; ic < A.c; ic++) {
                double aij = A.get(ir, ic);
                double xj = x.get(ic);
                rx += aij * xj;
            }
            res.set(0, ir, rx);

        }

        return res;
    }

    static MatDouble AxB(final MatDouble A, final MatDouble B) {
        MatDouble C = new MatDouble(A.r, B.c);
        C.zero();
        for (int ii = 0; ii < A.c; ii++) {
            MatDouble ai = A.getColumn(ii);
            ai.print();
            for (int jj = 0; jj < A.r; jj++) {
                MatDouble bj = B.getRow(jj);
                bj.print();

                Double cij = dot(ai, bj.t());
                C.set(ii, jj, cij);
                // C.print();

            }
        }
        return C;

    }

    static Mat AxB(final Mat A, final Mat B) {

        assert (A.r == B.c);
        assert (A.c == B.r);
        Mat C = new Mat(A.r, B.c);
        C.zeros();
        for (int ii = 0; ii < A.r; ii++) {
            Mat ai = A.getRow(ii);
            // ai.print();
            for (int jj = 0; jj < B.c; jj++) {
                Mat bj = B.getColumn(jj);
                // bj.print();

                Double cij = dot(ai, bj);
                C.set(ii, jj, cij);
                // C.print();

            }
        }
        return C;

    }

    static MatDouble Axmult(final MatDouble A, final MatDouble x) {

        MatDouble res = x.cloneMatrix().zeros();
        for (int ir = 0; ir < A.r; ir++) {
            double rx = 0;
            for (int ic = 0; ic < A.c; ic++) {
                Double aij = A.get(ir, ic);
                Double xj = x.get(ic);
                rx += aij * xj;
            }
            res.set(0, ir, rx);

        }

        return res;
    }

    // y - a*x
    static Mat alphaxmy(final double alpha, final Mat x, final Mat y) {
        // check sanity of the data:
        Mat vres = x.cloneMatrix().zeros();
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {
            vres.data[ix] = y.get(ix) - x.data[ix] * alpha;

        }
        return vres;
    }

    static MatDouble alphaxmy(final Double alpha, final MatDouble x, final MatDouble y) {
        // check sanity of the data:
        MatDouble res = new MatDouble(x.r, x.c);
        res.zero();
        ;
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {
            Double a = y.get(ix) - x.get(ix) * alpha;
            res.set(ix, a);

        }
        return res;
    }

    static Mat alphaxpy(final double alpha, final Mat x, final Mat y) {
        // check sanity of the data:
        Mat vres = x.cloneMatrix().zeros();
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {
            vres.data[ix] = x.data[ix] * alpha + y.get(ix);

        }
        return vres;
    }

    // alpha * x; alpha scalar, x vector (1:m,1)
    static MatDouble alphabyx(final Double alpha, MatDouble x) {
        // check sanity of the data:
        MatDouble res = new MatDouble(x.r, x.c);
        res.zero();
        ;
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {

            Double a = x.get(ix) * alpha;
            res.set(ix, a);

        }
        return res;
    }

    /*
     * a vect + b vect = c vect
     */
    static MatDouble xplusy(final MatDouble x, MatDouble y) {
        // check sanity of the data:
        MatDouble res = new MatDouble(x.r, x.c);
        res.zero();
        ;
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {

            Double a = x.get(ix) + y.get(ix);
            res.set(ix, a);

        }
        return res;
    }

    static MatDouble alphaxpy(final Double alpha, MatDouble x, final MatDouble y) {
        // check sanity of the data:
        MatDouble res = new MatDouble(x.r, x.c);
        res.zero();
        ;
        for (int ix = 0; ix < Math.max(x.r, x.c); ix++) {

            Double a = x.get(ix) * alpha + y.get(ix);
            res.set(ix, a);

        }
        return res;
    }

    static Mat Axpy(final Mat A, final Mat x, final Mat y) {
        // A.print();
        // x.print();
        // y.print();

        for (int ic = 0; ic < A.c; ic++) {
            double alphax = x.get(0, ic);
            for (int ir = 0; ir < A.r; ir++) {
                double aij = A.get(ir, ic);
                double res = aij * alphax;
                double psiy = y.get(0, ic);
                y.set(0, ic, psiy + aij * res);
            }
        }
        // y.print();

        return y;
    }

    // verify
    static MatDouble Ax(final MatDouble A, final MatDouble x) {
        // MatDouble resx = x.cloneMatrix().zeros();;
        MatDouble resx = new MatDouble(x.r, x.c);
        resx.zero();
        ;
        for (int ic = 0; ic < A.c; ic++) {

            Double acc = 0.;
            for (int ir = 0; ir < A.r; ir++) {
                Double alphax = x.get(0, ir);
                Double aij = A.get(ic, ir);
                Double res = aij * alphax;
                acc += res;

            }
            resx.set(0, ic, acc);
            // resx.print();
        }
        return resx;

    }

    static Mat Ax(final Mat A, final Mat x) {
        // MatDouble resx = x.cloneMatrix().zeros();;
        Mat resx = new Mat(A.r, x.c);
        resx.zeros();
        ;
        for (int ir = 0; ir < A.r; ir++) {
            Mat rA = A.getRow(ir);
            double acc = 0;
            for (int ic = 0; ic < A.c; ic++) {
                double d = rA.get(0, ic) * x.get(ic, 0);
                acc += d;
            }
            resx.set(ir, 0, acc);

        }

        // double acc = 0.;
        // for(int ir = 0; ir < A.r ; ir++ ){
        // double alphax = x.get(0,ir);
        // double aij = A.get( ir,ic) ;
        // double res = aij * alphax;
        // acc+=res; }

        // resx.set(0, ic, acc);
        // resx.print(); }

        return resx;

    }

    static MatDouble Axpy(final MatDouble A, final MatDouble x, final MatDouble y) {
        // A.print();
        // x.print();
        // y.print();

        for (int ic = 0; ic < A.c; ic++) {
            double alphax = x.get(0, ic);
            for (int ir = 0; ir < A.r; ir++) {

                Double aij = A.get(ir, ic);
                Double res = aij * alphax;
                Double psiy = y.get(0, ic);
                y.set(0, ic, psiy + aij * res);
            }
        }
        // y.print();

        return y;
    }

    static Mat Axmy(final Mat A, final Mat x, final Mat y) {
        // A.print();
        // x.print();
        // y.print();

        for (int ic = 0; ic < A.c; ic++) {
            double alphax = x.get(0, ic);
            for (int ir = 0; ir < A.r; ir++) {
                double aij = A.get(ir, ic);
                double res = aij * alphax;
                double psiy = y.get(0, ic);
                y.set(0, ic, psiy - aij * res);
            }
        }
        // y.print();

        return y;
    }

    static MatDouble Axmy(final MatDouble A, final MatDouble x, final MatDouble y) {
        // A.print();
        // x.print();
        // y.print();

        for (int ic = 0; ic < A.c; ic++) {
            double alphax = x.get(0, ic);
            for (int ir = 0; ir < A.r; ir++) {
                Double aij = A.get(ir, ic);
                Double res = aij * alphax;
                Double psiy = y.get(0, ic);
                y.set(0, ic, psiy - aij * res);
            }
        }
        // y.print();

        return y;
    }

    static Mat diag(final Mat A) {

        A.cloneMatrix();
        int dimmax = Math.max(A.r, A.c);
        Mat Id = new Mat(dimmax, dimmax);
        Id = Id.zeros();

        for (int i = 0; i < A.c; i++) {
            double aii = A.data[i];
            Id.set(i, i, aii);
        }
        return Id;

    }

    /**
     * A the input is a vector ,
     * return matrix A.c, A.r ...
     * return sqare matrix with diag a00, a11, a22
     * 
     */
    static Mat diag2(final Mat A) {
        int dim = Math.max(A.r, A.c);
        Mat Id = new Mat(dim, dim);
        Id = Id.zeros();

        for (int i = 0; i < dim; i++) {
            double aii = A.data[i];
            Id.set(i, i, aii);
        }
        return Id;

    }

    static MatDouble diag(final MatDouble A) {

        MatDouble Id = (MatDouble) A.cloneMatrix();
        Id = (MatDouble) Id.zeros();
        for (int i = 0; i < A.c; i++) {
            Double aii = A.get(i, i);
            Id.set(i, i, aii);
        }
        return Id;
    }

    static Mat diag_vector(final Mat A) {

        Mat Id = new Mat(1, A.c);
        Id = Id.zeros();
        for (int i = 0; i < A.c; i++) {
            double aii = A.get(i, i);
            Id.data[i] = aii;// Math.sqrt(Math.abs(aii));
        }
        return Id;
    }

    static MatDouble diag_vector(final MatDouble A) {

        MatDouble Id = new MatDouble(1, A.c);
        Id = (MatDouble) Id.zeros();
        for (int i = 0; i < A.c; i++) {
            Double aii = A.get(i, i);
            Id.data[i] = Math.sqrt(Math.abs(aii));
        }
        return Id;
    }

    public static double dot(final Mat Ac, final Mat Bc) {
        boolean b = Ac.r == Bc.r;
        double res = 0;
        for (int i = 0; i < Ac.r; i++) {
            double d1 = Ac.get(0, i);
            double d2 = Bc.get(i, 0);
            res += d1 * d2;
        }
        return res;
    }

    public static Double dot(final MatDouble Ac, final MatDouble Bc) {
        boolean b = Ac.r == Bc.r;
        int maxdim = Math.max(Ac.r, Ac.c);
        double res = 0;
        for (int i = 0; i < maxdim; i++) {
            Double d1 = Ac.get(0, i);
            Double d2 = Bc.get(i, 0);
            res += d1 * d2;
        }
        return res;
    }

    static Vec2d eigenValues2x2(final Mat A2x2) {
        if ((A2x2.r == A2x2.c) && (A2x2.r == 1) && (A2x2.c == 1)) {
            System.err.println("thee matrix is not a matrix 2x2");
            return null;
        }
        double a = A2x2.get(0);
        double b = A2x2.get(1);
        double c = A2x2.get(2);
        double d = A2x2.get(3);
        double A = 1;
        double B = -(a + d);
        double C = (a * d - b * c);
        Vec2d lambdas = QuadraticSolver.Quadratic(A, B, C);
        return lambdas;
    }

    static Double norm(final MatDouble A, NORM norm) {
        Double dnorm;

        switch (norm) {
            case l1: {

                Double maxA = 0.;
                for (int ic = 0; ic < A.c; ic++) {
                    Double maxAij = 0.;
                    for (int ir = 0; ir < A.r; ir++) {
                        maxAij += Math.abs(A.get(ir, ic));
                    }
                    maxA = Math.max(maxAij, maxA);
                }

                dnorm = maxA;
                break;
            }
            case l2: {
                if (A.r == 1 || A.c == 1) {
                    int ncomponents = Math.max(A.r, A.c);
                    Double acc = 0.;
                    for (int i = 0; i < ncomponents; i++) {
                        Double c = (Double) A.get(i);
                        acc += c * c;
                    }
                    dnorm = Math.sqrt(acc);
                } else {
                    dnorm = A.norm2();
                }

                break;

            }
            case Infinity: {
                Double maxAc = 0.;
                for (int ir = 0; ir < A.r; ir++) {
                    Double accRow = 0.;
                    for (int ic = 0; ic < A.c; ic++) {

                        accRow += Math.abs(A.get(ic, ir));
                    }

                    maxAc = Math.max(maxAc, accRow);
                }

                dnorm = maxAc;

                break;
            }
            case Frobenius: {
                clearConsole();
                A.print();

                Double Aiiacc = 0.;
                for (int i = 0; i < A.r; i++) {
                    for (int ic = 0; ic < A.c; ic++) {

                        Double Aij = Math.abs(A.get(i, ic));
                        Aiiacc += Aij * Aij;

                    }

                }
                dnorm = Math.sqrt(Aiiacc);
                break;

            }
            default:
                dnorm = 0.;

        }

        return dnorm;
    }

    static Double norm(final Mat A, NORM norm) {
        Double dnorm;
        switch (norm) {
            case l1: {

                Double maxA = 0.;
                for (int ic = 0; ic < A.c; ic++) {
                    Double maxAij = 0.;
                    for (int ir = 0; ir < A.r; ir++) {
                        maxAij += Math.abs(A.get(ir, ic));
                    }
                    maxA = Math.max(maxAij, maxA);
                }

                dnorm = maxA;
                break;
            }
            case l2: {
                if (A.r == 1 || A.c == 1) {
                    int ncomponents = Math.max(A.r, A.c);
                    Double acc = 0.;
                    for (int i = 0; i < ncomponents; i++) {
                        Double c = A.data[i];
                        acc += c * c;
                    }
                    dnorm = Math.sqrt(acc);
                } else {
                    dnorm = A.norm2();
                }

                break;

            }
            case Infinity: {
                double maxAc = 0;
                for (int ir = 0; ir < A.r; ir++) {
                    double accRow = 0;
                    for (int ic = 0; ic < A.c; ic++) {

                        accRow += Math.abs(A.get(ic, ir));
                    }

                    maxAc = Math.max(maxAc, accRow);
                }

                dnorm = maxAc;

                break;
            }
            case Frobenius: {
                clearConsole();
                A.print();

                double Aiiacc = 0;
                for (int i = 0; i < A.r; i++) {
                    for (int ic = 0; ic < A.c; ic++) {

                        double Aij = Math.abs(A.get(i, ic));
                        Aiiacc += Aij * Aij;

                    }

                }
                dnorm = Math.sqrt(Aiiacc);
                break;

            }
            default:
                dnorm = 0.;

        }
        return dnorm;
    }

    static Mat ForwardSubstituionRow(Mat L, Mat b) {
        assert (L.r == b.r);
        Mat X = new Mat(L.r, 1);

        for (int j = 0; j < L.r; j++) {
            double sumAcc = 0;
            for (int i = 0; i < j + 1; i++) {

                double dji = L.get(j, i);
                double xi = X.get(i, 0);
                sumAcc += xi * dji;
            }
            double djj = L.get(j, j);
            double bj = b.get(j, 0);
            double r = (bj - sumAcc) / djj;
            X.set(j, 0, r);

        }

        return X;
    }

    static Mat BackSubstitutionRow(Mat U, Mat b) {
        assert (U.r == b.r);
        Mat X = new Mat(U.r, 1);
        clearConsole();
        ;
        U.print();
        b.print();
        for (int j = U.r - 1; j >= 0; j--) {
            double bii = b.get(j, 0);
            double Uii = U.get(j, j);
            double sumAcc = 0;

            for (int i = j + 1; i < U.c; i++) {
                U.print();
                b.print();
                double uji = U.get(j, i);
                double bi0 = b.get(i, 0);
                ;
                System.out.println(" " + j + " " + i + " " + uji + " " + bi0);

                sumAcc += uji * bi0;
            }
            System.out.println(" " + sumAcc);
            double dx = (bii - sumAcc) / Uii;
            // VIP: update the same vector .
            b.set(j, 0, dx);
            b.print();
            clearConsole();

        }
        X = b;
        X.print();
        return X;

    }

    static class Iterative {

        static class Krylov {
            public static class BiCGStabilization {
                static class BiCGStabilizationResult {
                    MatDouble x;
                    List<Double> errTacker;
                    int nIters;

                    BiCGStabilizationResult() {
                    }

                    BiCGStabilizationResult(MatDouble x) {
                        this.x = x;
                    }

                    BiCGStabilizationResult(MatDouble x, List<Double> errTacker) {
                        this.x = x;
                        this.errTacker = errTacker;
                    }

                    BiCGStabilizationResult(MatDouble x, List<Double> errTacker, int nIters) {
                        this.x = x;
                        this.errTacker = errTacker;
                        this.nIters = nIters;
                    }
                }

                public static BiCGStabilizationResult BiCGStabilization(final MatDouble A, final MatDouble b) {
                    int max_iter = 12;
                    int current_iter = 0;
                    List<Double> errTacker = new ArrayList<Double>();
                    Double res_tol = 1e-9;
                    MatDouble x = b.cloneMatrix().zeros();
                    MatDouble p = b.cloneMatrix().zeros();
                    MatDouble r = Axpy(A, x, b);
                    p = r;
                    MatDouble Ap = Ax(A, p);
                    MatDouble r0s = r;

                    Double rho = dot(r0s, r);
                    Double residual = Matrix.norm(r, NORM.l2);
                    ;
                    errTacker.add(residual);

                    A.print();

                    p.print();
                    while (current_iter < max_iter) {
                        Double alpha = dot(r, r0s);
                        Double alpha1 = dot(Ap, r0s);
                        alpha = alpha / alpha1;
                        MatDouble s = alphaxmy(alpha, Ap, r);
                        // s.print("s");
                        MatDouble As = Ax(A, s);
                        // As.print("As");

                        Double o0 = dot(As, s);
                        Double o1 = dot(As, As);
                        Double omega = o0 / o1;
                        // x = x +alpha *p+ omega *s
                        // the interpolation
                        // x.print();
                        x = alphaxpy(alpha, p, x);
                        // x.print();
                        MatDouble term1 = alphabyx(omega, s);
                        // term1.print();
                        x = xplusy(x, term1);
                        // x.print();
                        Double rho_old = rho;
                        // new residual interpolated
                        // s- omega*As
                        r = alphaxmy(omega, As, s);

                        rho = dot(r, r0s);
                        Double beta = rho / rho_old * alpha / omega;
                        MatDouble aux = alphaxmy(omega, Ap, p);
                        p = alphaxpy(beta, aux, r);
                        p.print();
                        Ap = Ax(A, p);
                        current_iter++;
                        residual = Matrix.norm(r, NORM.l2);
                        ;
                        errTacker.add(residual);
                    }

                    return new BiCGStabilizationResult(x, errTacker, current_iter);

                }

            }

            public static class BiCG {

                static class BiCGResult {
                    MatDouble x;
                    List<Double> errTacker;
                    int nIters;

                    BiCGResult() {
                    }

                    BiCGResult(MatDouble x) {
                        this.x = x;
                    }

                    BiCGResult(MatDouble x, List<Double> errTacker) {
                        this.x = x;
                        this.errTacker = errTacker;
                    }

                    BiCGResult(MatDouble x, List<Double> errTacker, int nIters) {
                        this.x = x;
                        this.errTacker = errTacker;
                        this.nIters = nIters;
                    }
                }

                public static BiCGResult BiCG(final MatDouble A, final MatDouble b) {
                    int max_iter = 2;
                    int current_iter = 0;
                    List<Double> errTacker = new ArrayList<Double>();
                    Double res_tol = 1e-9;
                    MatDouble x = b.cloneMatrix().zeros();
                    MatDouble p = b.cloneMatrix().zeros();
                    MatDouble r = Axpy(A, x, b);
                    r.print();
                    p = r;
                    MatDouble rs = r;
                    MatDouble pstart = p;
                    Double r2 = dot(rs, r);
                    MatDouble At = A.t();
                    A.print();
                    At.print();
                    p.print();

                    MatDouble Ap = Ax(A, p);
                    MatDouble Atpstart = Ax(At, pstart);
                    Ap.print();
                    Atpstart.print();
                    Double residual = Matrix.norm(r, NORM.l2);
                    ;
                    while (current_iter < max_iter) {
                        MatDouble Apt = Ap.t();
                        Apt.print();
                        pstart.print();
                        Double alpha = dot(Apt, pstart);
                        alpha = r2 / alpha;
                        p.print();
                        // x = x + alpha*p
                        x = alphaxpy(alpha, p, x);
                        x.print();
                        // r = r - alpha*Ap
                        r = alphaxmy(alpha, Ap, r);
                        r.print();
                        // rstart = rstart - alpha*Atps
                        rs = alphaxmy(alpha, Atpstart, rs);
                        rs.print();
                        Double r2_old = r2;
                        r2 = dot(r, rs);
                        Double beta = r2 / r2_old;
                        /*
                         * 
                         * p = r + beta * p;
                         * ps = rs + beta * ps;
                         * Ap = A * p;
                         * ATps = AT * ps;
                         */
                        p = alphaxpy(beta, p, r);
                        p.print();
                        pstart = alphaxpy(beta, pstart, rs);
                        pstart.print();
                        Ap = Ax(A, p);
                        Atpstart = Ax(At, pstart);
                        Atpstart.print();

                        residual = Matrix.norm(r, NORM.l2);
                        ;
                        errTacker.add(residual);
                        current_iter++;
                    }

                    return new BiCGResult();
                }

            }

            public static void FOM(MatDouble A, MatDouble b) {
                MatDouble x = new MatDouble(A.r, 1);
                x = x.zeros();
                MatDouble r0 = Axmy(A, x, b);
                r0.print();
                Matrix.Arnolid_MGS.Arnoldi_MGS(A, r0, 10);

            }

            public static void FOM(Mat A, Mat b) {
                Mat x = new Mat(A.r, 1);
                x.zeros();
                // compute the residue r0
                Mat r0 = Axmy(A, x, b);
                // maximum number of dimension of krylov subspaces search
                int restart = 10;
                Matrix.Arnolid_MGS.Arnolid_MGS(A, b, restart);
                // Arnolid_MGS()
                UpperHessenbergLinearystemResult upperRes = Iterative.Krylov.UpperHessenbergLinearystem
                        .UpperHessenbergLinearystem(A, new Mat());

            }

            static class UpperHessenbergLinearystemResult {
                Mat y;
                Mat resvec;

            }

            static class UpperHessenbergLinearystem {
                /**
                 * transform
                 * 
                 */
                public static class GaussEliminationResult {
                    Mat H;
                    Mat b;

                    GaussEliminationResult(Mat H, Mat b) {
                        this.H = H;
                        this.b = b;
                    }

                }

                public static GaussEliminationResult GaussElimination(Mat A, double beta) {
                    A.print();
                    Mat b = new Mat(A.r, 1);
                    b.set(0, 0, 13.19);
                    b.set(0, 0, beta);
                    for (int i = 0; i < A.r - 1; i++) {
                        double dip1i = A.get(i + 1, i);
                        double dii = A.get(i, i);
                        double k = -dip1i / dii;
                        if (Double.isNaN(k)) {
                            k = 0;
                        }
                        for (int ii = i; ii < A.c; ii++) {

                            double a = A.get(i + 1, ii);
                            double bb = k * A.get(i, ii);
                            double u = a + bb;
                            A.set(i + 1, ii, u);
                            // A.print();
                        }

                        double dd11 = b.get(i + 1, 0) + k * b.get(i, 0);
                        b.set(i + 1, 0, dd11);
                    }
                    return new GaussEliminationResult(A, b);

                }

                public static Mat backwardSubs(Mat A, Mat b) {
                    Mat x = new Mat(A.c, 1);
                    x.zeros();
                    double xm = b.get(A.c - 1, 0) / A.get(A.c - 1, A.c - 1);
                    x.set(x.r - 1, 0, xm);
                    // x.print();
                    for (int i = x.r - 2; i >= 0; i--) {
                        double bk = b.get(i, 0);
                        double hii = A.get(i, i);
                        double invhii = 1. / A.get(i, i);

                        // System.out.println(hii);
                        double sum = 0;

                        for (int k = i + 1; k < A.c; k++) {
                            double dd = A.get(i, k);
                            double xx = x.get(k, 0);

                            // System.out.println(dd+"*"+xx);
                            sum += dd * xx;
                        }
                        double aa = invhii * (bk - sum);
                        x.set(i, 0, aa);
                        // x.print();

                    }

                    return x;

                }

                public static UpperHessenbergLinearystemResult UpperHessenbergLinearystem(Mat A, Mat r0) {

                    GaussEliminationResult gaussRes = GaussElimination(A, 13.19);
                    Mat xa = backwardSubs(gaussRes.H, gaussRes.b);
                    return new UpperHessenbergLinearystemResult();

                    // backwardSubs(A, b);
                    // Mat mmm = createMatrixFromString("20 -12 -5;"+"0 9 -7.25;"+"0 0 2.65");
                    // Mat yyy =createMatrixFromString("10; 22.5; 45.22;");
                    // mmm.print();
                    // yyy.print();
                    // Mat x = backwardSubs(mmm, yyy);

                    // Mat resy = Axmult(mmm, x);
                    // resy.print();

                }

            }
        }

        static class SOR {
            enum SORType {
                Jacobi,
                Gauss_Seidel,
            }

            static class SORResult {
                SORType sortype;
                Mat M;
                Mat N;
                Mat b;
                Mat x;
                List<Double> errTacker;

                SORResult(Mat x, List<Double> errTacker) {
                    this.errTacker = errTacker;
                    this.x = x;

                }

                SORResult() {
                }

                // jacobici
                SORResult(Mat M, Mat N) {
                    errTacker = new ArrayList<Double>();
                    this.M = M;
                    this.N = N;
                    sortype = SORType.Jacobi;

                }

                SORResult(Mat M, Mat N, Mat b) {
                    errTacker = new ArrayList<Double>();
                    this.M = M;
                    this.N = N;
                    this.b = b;
                    sortype = SORType.Gauss_Seidel;
                }

            }

            static SORResult decomposed(final Mat A, double omega, SORType sortype) {
                SORResult res;

                if (sortype == SORType.Jacobi) {
                    Mat M = Matrix.diag(A);
                    Mat N = Mat.subs(M, A);
                    res = new SORResult(M, N);
                } else {// sortype == SORType.Gauss_Seidel
                    res = new SORResult();

                }
                return res;

            }

            static SORResult SORSolve(final Mat A, final Mat b, double omega) {
                List<Double> errTacker = new ArrayList<Double>();
                double ERR_TOL = 1e-4;
                Mat x = b.cloneMatrix().zeros();

                double normb = Matrix.norm(b, NORM.l2);
                // Axpy(A, x0, b);
                Mat r = Axmy(A, x, b);
                r.print();
                double normr = Matrix.norm(r, NORM.l2);
                double errtest = normr / normb;
                if (errtest < ERR_TOL) {

                }
                SORResult partialRes = decomposed(A, 1.f, SORType.Jacobi);
                partialRes.M.print();
                partialRes.N.print();
                int iter = 0;
                int maxIter = 100;
                while (iter < maxIter) {
                    Mat xold = x;
                    // x.print();
                    x = Axmult(partialRes.N, x);
                    // x.print();
                    x = x.add(b);
                    // b.print();
                    // x.print();

                    for (int ir = 0; ir < partialRes.M.r; ir++) {
                        double xi = x.get(ir, 0);
                        double dii = partialRes.M.get(ir, ir);
                        x.set(ir, 0, xi / dii);

                    }
                    // x.print();

                    xold.sub(x);
                    // xold.print();
                    double errnew = Matrix.norm(xold, NORM.l1);
                    errTacker.add(errnew);
                    if (errnew <= ERR_TOL) {
                        break;
                    }

                    iter++;
                }

                return new SORResult(
                        x, errTacker);
            }

        }

        static class CGIter {
            static class CGResult {
                Mat x;
                List<Double> errTacker;
                int nIters;

                CGResult() {
                }

                CGResult(Mat x) {
                    this.x = x;
                }

                CGResult(Mat x, List<Double> errTacker) {
                    this.x = x;
                    this.errTacker = errTacker;
                }

                CGResult(Mat x, List<Double> errTacker, int nIters) {
                    this.x = x;
                    this.errTacker = errTacker;
                    this.nIters = nIters;
                }
            }

            // n × n matrix A is symmetric (i.e., AT = A), positive-definite (i.e. xTAx > 0
            // for all non-zero vectors x in Rn), and real,
            // and b is known as well. We denote the unique solution of this system by x ∗
            // {\displaystyle \mathbf {x} _{*}} \mathbf{x}_*.
            static CGResult CSStandard(final Mat A, final Mat b) {
                List<Double> errTacker = new ArrayList<Double>();
                double res_tol = 1e-9;
                Mat x = b.cloneMatrix().zeros();
                Mat r = Axpy(A, x, b);
                Mat p = r.cloneMatrix();
                double r2 = Mat.dot(r, r);
                double rold = r2;
                rold *= (res_tol * res_tol);

                double normresiter = Matrix.norm(r, NORM.l2);
                int iter = 0;
                int iterMax = 10;
                while (iter < iterMax && r2 > res_tol) {
                    Mat s = Matrix.Axmult(A, p);
                    double dotpa = Mat.dot(s, r);
                    double alphalong = r2 / dotpa;
                    // p.mult(alphalong);
                    x = alphaxpy(alphalong, p, x);
                    r = alphaxmy(alphalong, s, r);
                    rold = r2;
                    r2 = Mat.dot(r, r);
                    double beta = r2 / rold;
                    // the direction
                    p = alphaxpy(beta, p, r);
                    iter++;
                    errTacker.add(Matrix.norm(x, NORM.l2));
                }
                Mat xx = x;

                return new CGResult(x, errTacker, iter);

            }
            // https://www.sciencedirect.com/science/article/pii/0377042789900459

        }
    }

    static class QRExplicitShift {

        // H is hessenberg subdiagonal
        // f() searcts the right elemen of diagonal and check out if it is near zero.
        // when is near of 0 overwrite to 0.
        // if it is not 0 then jump to the previus entry diagonal and so on
        static class Pair<T> extends ArrayList {
            Pair(T x, T y) {
                add(0, x);
                add(1, y);
            }

            T idx1() {
                return (T) this.get(0);
            }

            T idx2() {
                return (T) this.get(1);

            }
        }

        /*
         * comprueba que la mat H es bidiagonal upper.
         * coprobando que no hay ceros a los largo de la izq de la diagonal
         */
        static Pair<Integer> searchDeflatingPoints(final Mat H, int z) {
            int i1 = z;
            int i2 = z;

            double EPSILON = 2.2204e-16;
            double normH = Matrix.norm(H, NORM.Frobenius);
            while (i1 > 0) {
                double oo = Math.abs(H.get(i1, i1 - 1));
                if (Math.abs(H.get(i1, i1 - 1)) < EPSILON * normH) {
                    H.set(i1, i1 - 1, 0);
                    if (i1 == i2) {
                        i2 = i1 - 1;
                        i1 = i1 - 1;
                        ;
                    } else {
                        return null;
                    }
                } else {
                    i1 = i1 - 1;
                }
            }
            return new Pair<Integer>(i1, i2);
        }

        /**
         * charecteristic polimial :pw-did()
         * 
         * pw-did() = lambda^2 -(a-d)lambda - b*c;
         * q = (a-d )/2;
         * q = b*c;
         * pw-did() = l^2 - 2pl -q
         * quad equa:
         * l = p +- sqrt(p2+q)
         * blabla
         * 
         * 
         * @param a
         * @param b
         * @param c
         * @param d
         *          | hi2-1,i2-1 hi2-1,i2 | = | a b |
         *          | hi2,i2-1 hi2,i2 | | b d |
         * 
         *          => | a-d b |
         *          | c 0 |
         * 
         */
        static double WilkinsonShift(double a, double b, double c, double d) {
            double k = d;
            double s = Math.abs(a) + Math.abs(b) + Math.abs(c) + Math.abs(d);
            if (s == 0) {
                return 0;
            }
            ;
            double q = (c / s) * (b / s);
            double p = .5 * ((a / s) - (d / s));
            double r = Math.sqrt(p * p + q);
            // if(Complex.Re(p)*Complex.Re(r)+Complex.Im(q)*Complex.Im(r)<0){}
            if (p * r < 0) {
                r = -r;
            }
            k = k - s * q / (p + r);
            return k;
        }

        /**
         * multliply PH = T
         * that is rotate using ge rotoation proyector for rows i , j and i+1,j
         * 
         * @param c
         * @param s
         * @param H
         * @param i
         * @return
         */

        static void AccumuateRotationQ(double c, double s, Mat Q, int i) {
            for (int j = 0; j < Q.r; j++) {

                double aij = Q.get(j, i);
                double aiplus1_j = Q.get(j, i + 1);
                double a = aij * c + aiplus1_j * s;
                double b = aiplus1_j * c - aij * s;
                Q.set(j, i, a);
                Q.set(j, i + 1, b);

            }

        }

        static Mat RotationGivensRotation(double c, double s, Mat H, int i) {
            H.print();
            // apply cos in vector row ----->i
            for (int j = i + 1; j < H.c; j++) {
                double aij = H.get(i, j);
                double aiplus1_j = H.get(i + 1, j);
                double a = aij * c + aiplus1_j * s;
                double b = aiplus1_j * c - aij * s;

                H.set(i, j, a);
                H.set(i + 1, j, b);
                // clearConsole();
                // H.print();

            }

            return null;

        }

        // es kla transpuesta...transponemos y hacemos la trotacion normal
        static Mat RotationGivensRotationT(double c, double s, Mat H, int i) {
            H.print();
            // apply cos in vector row ----->i
            int jco = i - 1;
            for (int j = 0; j < i + 1; j++) {
                double aij = H.get(j, jco);
                double aiplus1_j = H.get(j, jco + 1);
                double a = aij * c + aiplus1_j * s;
                double b = aiplus1_j * c - aij * s;

                H.set(j, jco, a);
                H.set(j, jco + 1, b);
                // clearConsole();

                // H.print();

            }
            // H.print();

            return null;

        }

        /*
         * 
         * gvl 4 standard givens rotation
         * return Vec2d.x = cos
         * return Vec2d.y = sin
         */
        static Vec2d GivensRotationVec2d(double a, double b) {
            Vec2d cs = new Vec2d(0, 0);
            double t;
            if (b == 0) {
                cs.x = 1.0;
                cs.y = 0.0;
            } else {
                if (Math.abs(b) > Math.abs(a)) {
                    t = -a / b;
                    cs.y = 1.0 / Math.sqrt(1 + t * t);
                    cs.x = cs.y * t;
                } else {
                    t = -b / a;
                    cs.x = 1.0 / Math.sqrt(1 + t * t);
                    cs.y = cs.x * t;
                }

            }
            return cs;

        }

        /**
         * givens rotation : apply operator Pij to vector X .
         * 
         * @param a
         * @param b
         * @return
         */
        static double[] GivensRotation(double a, double b) {
            double dataresult[] = new double[4];
            // stuff for compute.
            double himimus1i;
            double hii;
            double c;
            double s;
            if (b == 0) {
                c = 1;
                s = 0;
            }
            if (a == 0) {
                c = 0;
                s = 1;
                a = b;
                b = 0;
            }
            // std way to rotate plane using givens .
            double mu = a / Math.abs(a);
            double tau = Math.abs(a) + Math.abs(b);
            double nu = tau * Math.sqrt((a / tau) * (a / tau) + (b / tau) * (b / tau));

            // store the result
            c = Math.abs(a) / nu;
            s = mu * b / nu;

            hii = nu * mu;
            himimus1i = 0;
            dataresult[0] = c;
            dataresult[1] = s;
            dataresult[2] = hii;
            dataresult[3] = himimus1i;
            return dataresult;
        }

        QRExplicitShift() {
        }

        static void ReductionHessenberg(final Mat A) {
            int c = A.c;
            A.print();
            for (int i = 0; i < c; i++) {
                Mat houseX = A.getRowFromNToM(i, i + 1, A.c);
                // houseX.print();
                Mat Amn = A.getSubMatr(i, A.r, i + 1, A.c);
                // Amn.print();
                houseX = houseX.t();
                HouseholderVectorData houseData = HouseholderVector(houseX);
                Mat vHouseHolderNorm = houseData.v;
                double beta = houseData.d;
                // vHouseHolderNorm.print();
                // left mult
                Mat v = Mat.multVectorLeftByMatrix(vHouseHolderNorm, Amn);
                v.print();
                // vHouseHolderNorm.mult( beta);
                vHouseHolderNorm.print();
                // v. hay que transpnerla absurdo
                // (beta*v)*(v'*A(k+1:n,k:n)
                Mat reflDual = Mat.outerProduct(vHouseHolderNorm, v.t());
                clearConsole();
                reflDual.print();
                reflDual.t().print();

                Amn.sub(reflDual);
                Amn.print();
                A.mergeMat(i, i + 1, A.r, A.c, Amn);

                Mat AmnT = A.getSubMatr(i + 1, A.r, 0, A.c);
                AmnT.print();
                AmnT.print();
                // A(:,k+1:n)*v
                // test
                Mat vnew = AmnT.multMatrixRightVector(AmnT, vHouseHolderNorm);
                vHouseHolderNorm.print();

                vnew.print();
                vnew.print();
                Mat ref = Mat.outerProduct(vnew, vHouseHolderNorm.t());
                ref.print();

                // H(1:n,k+1:n) = H(1:n,k+1:n) - v*(u');
                AmnT = Mat.subs(AmnT, ref);
                AmnT.print();
                AmnT.print();
                A.mergeMat(i, i + 1, A.r, A.c, AmnT);
                A.print();
                A.print();

            }
        }

        /*
         * 
         * 0.5201, -1.2276, 0.2434, 0.5608, -0.3034,
         * 1.2948, -0.3267, 0.4813, -0.4543, 0.5032,
         * 0, 1.1999, -0.4696, -3.0671, 1.2018,
         * 0, 0, 1.4253, 0.8891, 0.4630,
         * 0, 0, 0, -2.3087, -1.7126,
         */
        static void HessembergExpliticitQR(final Mat H, final Mat Q, int iter) {

            Pair<Integer> i1i2 = searchDeflatingPoints(H, H.c - 1);
            int i1 = i1i2.idx1();
            int i2 = i1i2.idx2();
            if (i2 == 0) {
                return;
            }
            double a = H.get(i2 - 1, i2 - 1);
            double b = H.get(i2 - 1, i2);
            double c = H.get(i2, i2 - 1);
            double d = H.get(i2, i2);
            double k = WilkinsonShift(a, b, c, d);
            // (W-kId)x = kx;
            double dii = H.get(i1, i1);
            H.set(i1, i1, dii - k);
            // transorm the matrix H a upper strict triangular.
            // scan form 1,1 to 4,4, applying rotations to H
            H.print();
            // store c,s rotations , index by diagonal.
            // first apply this values to PX
            // after we`ll use for rotation left side XP
            double csrot[] = new double[i2 - i1 + 1];
            double ssrot[] = new double[i2 - i1 + 1];
            int cntlist = 0;
            // first pass: compute c,s and rotae
            for (int i = i1; i < i2; i++) {
                double hii = H.get(i, i);
                double hiplus1i = H.get(i + 1, i);

                // change the column that rotate
                double[] data = GivensRotation(hii, hiplus1i);
                double cc = (double) data[0];
                double ss = (double) data[1];
                double aa = (double) data[2];
                double bb = (double) data[3];
                csrot[cntlist] = cc;
                ssrot[cntlist++] = ss;
                H.set(i, i, aa);
                H.set(i + 1, i, bb); // just 0
                H.print();
                double aiplus1iplus1 = H.get(i + 1, i + 1);

                H.set(i + 1, i + 1, aiplus1iplus1 - k);
                H.print();
                RotationGivensRotation(cc, ss, H, i);
                H.print();
            }

            // step 2:
            // step 2 : apply the next operator using the vector that we have calculated
            // above
            for (int i = i1; i < i2; i++) {
                double cs = csrot[i];
                double ss = ssrot[i];
                RotationGivensRotationT(cs, ss, H, i + 1);
                AccumuateRotationQ(cs, ss, Q, i);
                double d2ii = H.get(i, i);
                H.set(i, i, d2ii + k);
                // H.print();
                Q.print();

            }
            // H(i2,i2) = H(i2,i2) + kappa;

            return;

        }

        static void SchurDecomposition(final Mat A) {
            int iter = 10000;

            Mat H = new Mat(new double[] {
                    0.5201, -1.2276, 0.2434, 0.5608, -0.3034,
                    1.2948, -0.3267, 0.4813, -0.4543, 0.5032,
                    0, 1.1999, -0.4696, -3.0671, 1.2018,
                    0, 0, 1.4253, 0.8891, 0.4630,
                    0, 0, 0, -2.3087, -1.7126,
            }, 5, 5);
            Mat Q = new Mat(new double[] {
                    1.0000, 0, 0, 0, 0,
                    0, -0.0154, -0.8579, 0.3189, 0.4027,
                    0, -0.0269, -0.5051, -0.6624, -0.5526,
                    0, -0.6165, 0.0878, -0.5255, 0.5797,
                    0, 0.7868, 0.0347, -0.4282, 0.4433,
            }, 5, 5);

            // ReductionHessenberg(A);
            HessembergExpliticitQR(H, Q, iter);

        }

        static class QRExplicitShiftResult {
            QRExplicitShiftResult() {
            }
        }
    }

    static class JacobiEigen {
        static class JacobiEigenResult {
            Mat V; // A = LL`
            Mat D; // A = R`R
            List<Double> errtrackList;

            JacobiEigenResult(Mat V, Mat D) {
                this.D = D;
                this.V = V;
            }

            JacobiEigenResult(Mat V, Mat D, List<Double> errtrackList) {
                this.D = D;
                this.V = V;
                this.errtrackList = errtrackList;
            }

        }

        // find the matrix C that is similar to A
        // similar is: unitary (pertubations arent amplified) amd preserve symmetry:
        // norm actions are conserve
        // U'AU=T
        /**
         * a2pp+a2qq+2a2qq=-..
         * bpp bpq
         * bqp bqq
         * 
         * 
         * @param A
         * @param p
         * @param q
         */
        static class PartialSchurDecompositionReturn {
            Mat S;
            Mat U;

            PartialSchurDecompositionReturn(Mat S, Mat U) {
                this.S = S;
                this.U = U;

            }
        }

        static PartialSchurDecompositionReturn SymetricSchurDecomposition(final Mat A, Mat U, int p, int q) {
            double apq = A.get(p, q);
            double c;
            double s;
            if (apq == 0) {
                c = 1;
                s = 0;
            } else {
                double app = A.get(p, p);
                double aqq = A.get(q, q);
                // discriminant
                double tau = (aqq - app) / (2.0 * apq);
                double tan;
                if (tau >= 0.0) {
                    tan = 1.0 / (tau + Math.sqrt(1 + tau * tau));
                } else {
                    tan = 1.0 / (tau - Math.sqrt(1 + tau * tau));
                }
                c = 1.0 / (Math.sqrt(1.0 + tan * tan));
                s = tan * c;
            }

            /**
             * multiply transpose rotation matrix by matrix A .
             * using the [c,-s;s, c]''
             * 
             * pero esto es una mierda... come memoria a tope...se
             * puede hacer todo usando solo un loop..
             * y sobre todo se tpuede no duplicar toooooda la matrix
             */

            // step : [c, s; -s, c]'A [c, s; -s, c]
            clearConsole();
            A.print();
            Mat Anew = A.cloneMatrix();
            // step1 A= [c, s; -s, c]'A
            for (int iac = 0; iac < A.c; iac++) {
                double anewpq = c * A.get(p, iac) + A.get(q, iac) * (-s);
                double anewpq2 = s * A.get(p, iac) + A.get(q, iac) * (c);
                // System.out.println(anewpq2);
                Anew.set(p, iac, anewpq);
                Anew.set(q, iac, anewpq2);
            }

            Anew.print();
            Mat Anew2 = Anew.cloneMatrix();

            // A= A * [c, s; -s, c]
            for (int iar = 0; iar < Anew.r; iar++) {
                double anewpq = c * Anew.get(iar, p) + Anew.get(iar, q) * (-s);
                double anewpq2 = (s) * Anew.get(iar, p) + Anew.get(iar, q) * (c);

                Anew2.set(iar, p, anewpq);
                Anew2.set(iar, q, anewpq2);
            }

            Mat Unew = U.cloneMatrix();
            // V= V * [c, s; -s, c]
            for (int iar = 0; iar < U.r; iar++) {
                double anewpq = c * U.get(iar, p) + U.get(iar, q) * (-s);
                double anewpq2 = (s) * U.get(iar, p) + U.get(iar, q) * (c);

                U.set(iar, p, anewpq);
                U.set(iar, q, anewpq2);
            }
            // U.print();

            return new PartialSchurDecompositionReturn(Anew2, U);
        }

        static double computeJacobiErrorMinimiation(Mat A) {

            Mat offA = A.subs(A, Matrix.diag(A));
            double normF = Matrix.norm(offA, NORM.Frobenius);
            return normF;

        }

        static class SVDResult {

            Mat V;
            Mat S;
            Mat U;

            SVDResult() {
            }

            SVDResult(Mat V, Mat S, Mat U) {
                V = V;
                S = S;
                U = U;

            }

        }

        static void JacobiClassicSVDEigen(final Mat A) {

            // TEST_orderColumnMatByIdx();
            Mat Acpy = A.cloneDeepMatrix();
            // get the eigen/v/v from A
            JacobiEigenResult jEigenResult = JacobiEigen(Acpy);

            clearConsole();
            // jEigenResult.V.print();
            // jEigenResult.D.print();
            // transform D to diagonal matrix S = [sqrt(sii), ... sqrt(sii)]
            Mat D = Matrix.diag_vector(jEigenResult.D);
            // D.print();
            D = D.abs(D);
            // D = D.sortVector();
            // order the sigma matrix by descending order and store the inidices,

            Pair[] idxbp = descendOrderPair(D);
            Mat newD = orderColumnMatByIdx(D, idxbp);

            // recalulate de eigen values yto sigma values S
            for (int i = 0; i < newD.c; i++) {
                double d = 1. / newD.data[i];
                newD.set(0, i, d);
                // System.out.println(d);
            }
            // newD.print();
            newD = Matrix.diag(newD);
            // newD.print();
            // jEigenResult.V.print();
            // use the order indices y reorder de natrix V
            Mat newV = orderColumnMatByIdx(jEigenResult.V, idxbp);
            // newV.print();
            clearConsole();

            Mat rPar = Matrix.AxB(A, newV);
            rPar.print();
            newD.print();
            Matrix.AxB(rPar, newD).print();

            return;

        }

        // https://github.com/eeewxj/MATLAB/blob/master/%E6%95%B0%E5%80%BC%E5%88%86%E6%9E%90/jacobi_svd.m
        static JacobiEigenResult JacobiEigen(final Mat A) {
            List<Double> errTacker = new ArrayList<Double>();
            double dTOLERANCE = 1e-5;
            double iITERATION = 10;
            double delta = Matrix.norm(A, NORM.Frobenius);
            delta *= dTOLERANCE;
            Mat offA = A.subs(A, Matrix.diag(A));
            // offA.print();
            Mat U = Mat.eyes(A.r, A.c);
            double normF = Matrix.norm(offA, NORM.Frobenius);
            errTacker.add(normF);
            int cnt = 0;
            Mat S = A;
            while (cnt < 25) {
                // A.print();
                double maxAij = Double.NEGATIVE_INFINITY;
                int p = 0;
                int q = 0;
                for (int i = 0; i < S.r; i++) {
                    for (int ic = i + 1; ic < S.c; ic++) {
                        // System.out.println(A.get(i, ic));
                        double aij = S.get(i, ic);
                        aij = Math.abs(aij);
                        if (aij > maxAij) {
                            maxAij = aij;
                            p = i;
                            q = ic;

                        }

                    }

                }

                PartialSchurDecompositionReturn AU = SymetricSchurDecomposition(S, U, p, q);
                clearConsole();

                S = AU.S;
                U = AU.U;
                /*
                 * A.print();
                 * U.print();
                 * System.err.println(normFrobErr);
                 */
                double normFrobErr = computeJacobiErrorMinimiation(S);
                errTacker.add(normFrobErr);

                cnt++;

            }

            // A.print();
            // U.print();

            return new JacobiEigenResult(U, S, errTacker);

        }
    }

    static class BidiagonalizationHouseholder {
        // this process is the standard way of proceed.
        // but instead apply the vector in one column we apply the column and row
        // vectors using the respectives projector.
        static void Householder(Mat A) {
            List<Mat> columnHouseHolderVectors = new ArrayList<Mat>();
            List<Mat> rowHouseHolderVectors = new ArrayList<Mat>();

            int c = A.c;
            for (int i = 0; i < c - 1; i++) {

                // first step:
                /*
                 * first step: extract the vector which it permits transform and project the
                 * matrix ,
                 */

                // exxtract vector matrix
                // Mat Ac = A.getColumn(i);
                Mat houseX = A.getColumnFromNToM(i, i, A.r);

                houseX.zeros();
                Mat Amn = A.getSubMatr(i, A.c, i, A.r);
                Amn.print();
                // Amn.print();

                clearConsole();
                // A.print();
                // houseX.print();
                // 1.2 calculater the projcto householder and apply on columns of matrix .
                HouseholderVectorData houseData = HouseholderVector(houseX);
                Mat vHouseHolderNorm = houseData.v;
                // get the beta standard
                double beta = houseData.d;

                // vHouseHolderNorm.print();
                Mat u = vHouseHolderNorm.cloneDeepMatrix();
                vHouseHolderNorm.print();
                // u.print();
                clearConsole();

                Mat v = Mat.multVectorLeftByMatrix(vHouseHolderNorm.t(), Amn);
                // v.print();
                vHouseHolderNorm.mult(beta);
                vHouseHolderNorm.print();
                // u.print();
                Mat reflDual = Mat.outerProduct(vHouseHolderNorm, v.t());
                reflDual.print();
                Amn.sub(reflDual);
                Amn.print();
                A.mergeMat(i, i, A.c, A.r, Amn);
                // save the vector projector in a aray list.
                // we don`t need save this vector in matrix tthat we
                // computed. the next ccalculation won`t need it
                columnHouseHolderVectors.add(u.cloneDeepMatrix());
                // Mat up = u.getSubMatr(i+1, u.r , 0, 1);
                // A.mergeMat2(0, i+1, 1, A.r, up);
                // A.updateColumnVector(i, i+1, A.r, up);
                // A.print();

                A.print();

                // the next step: 2.0. it consists of extract the projector over the matrix
                // rows,
                // apply the operator and save this projector in a other specific list array.

                if (i + 2 <= c - 1) {

                    // get the current row ,
                    Mat houseY = A.getRowFromNToM(i, i + 1, A.c);
                    // houseY.print();
                    // compute house holder
                    HouseholderVectorData houseDatat = HouseholderVector(houseY.t());

                    // extract the matrix :D
                    Mat AmnY = A.getSubMatr(i + 1, A.c, i, A.r);
                    // AmnY.print();

                    Mat vy = Matrix.Ax(AmnY, houseDatat.v);
                    // vy.print();
                    // A.print();
                    Mat vhousetosave = houseDatat.v.cloneDeepMatrix();
                    // houseDatat.v.print();
                    houseDatat.v.mult(houseDatat.d);
                    // houseDatat.v.print();
                    Mat reflDualY = Mat.outerProduct(houseDatat.v, vy.t());
                    reflDualY = reflDualY.t();
                    // reflDualY.print();
                    // A(j:m,j+1:n) = A(j:m,j+1:n) - (A(j:m,j+1:n)*v)*(beta*v)';
                    AmnY.sub(reflDualY);
                    // AmnY.print();
                    // A(j:m,j+1:n)

                    A.mergeMat(i + 1, i, A.c, A.r, AmnY);
                    rowHouseHolderVectors.add(houseDatat.v.cloneDeepMatrix());
                    // A.print();

                    // extract the householder vector
                    // vhousetosave = vhousetosave.getSubMatr(0, 1, i+1, houseDatat.v.r );;
                    // vhousetosave.print();
                    // save the householder vector in matrix A
                    // irow of A , startrow in A, end row in A
                    // A.updateRowVector(0, i+2,A.r , vhousetosave);

                }

            }
            int is = columnHouseHolderVectors.size();
            int isa = rowHouseHolderVectors.size();
            Mat U = A.cloneDeepMatrix();
            Mat V = A.cloneDeepMatrix();
            U = U.zeros();
            V = V.zeros();

            // U.updateColumnVector(icolumn, fromStartRow, fromEndRow, v);

            for (int i = 0; i < columnHouseHolderVectors.size(); i++) {
                Mat houseColumn = columnHouseHolderVectors.get(i);
                houseColumn = houseColumn.getColumnFromNToM(0, 1, houseColumn.r);
                U.updateColumnVector(i, i + 1, U.r, houseColumn);
                U.print();
            }

            clearConsole();
            for (int i = 0; i < rowHouseHolderVectors.size(); i++) {
                Mat housevect = rowHouseHolderVectors.get(i + 1);
                housevect = housevect.getColumnFromNToM(0, 1, housevect.r);
                // V.updateColumnVector(icolumn, fromStartRow, fromEndRow, v);
                V.updateColumnVector(i + 1, i + 2, V.r, housevect);
                V.print();
                /*
                 * 
                 * no se por que pero este house holder vector no tiene el primer 1...en el
                 * vector!
                 * tengo que terminar.
                 * buscarque es eso de back accum
                 * repasar el SVD de Gkahan!
                 */

            }

            clearConsole();

        }
    }

    static class SVDGolubReinsch {

        static int searchReduceMatrix(final Mat A) {
            double dTOLERANCE = 1e-5;
            // A must be a sqare matrix
            if (A.c != A.r) {
                System.err.println("no ok! dimension doesn`t  agree");
            }
            int m = Math.max(A.c, A.r); // nxn matrix
            int iSearchMax = m;
            for (int i = m - 1; i >= 1; i--) {

                // System.out.println("" +Math.abs(A.get(i-1, i)));
                if ((Math.abs(A.get(i - 1, i)) > 0.00001)) {
                    iSearchMax = i;
                    break;
                }
                iSearchMax = i;
            }
            return iSearchMax;
        }

        static int searchSmallestSuperDiagonal(final Mat A) {
            double dTOLERANCE = 1e-5;
            // A must be a sqare matrix
            if (A.c != A.r) {
                System.err.println("no ok! dimension doesn`t  agree");
            }
            int m = Math.max(A.c, A.r);
            int iSearchMax = m;
            for (int i = m - 1; i >= 1; i--) {

                // System.out.println("" +Math.abs(A.get(i-1, i)));
                if (!(Math.abs(A.get(i - 1, i)) > 0.0001)) {
                    iSearchMax = i;
                    break;
                }
                // iSearchMax = i;
            }

            return iSearchMax;

        }

        static int searchSmallestDiagonal(final Mat A) {
            double dTOLERANCE = 1e-5;
            // A must be a sqare matrix
            if (A.c != A.r) {
                System.err.println("no ok! dimension doesn`t  agree");
            }
            int m = Math.max(A.c, A.r);
            int iSearchMax = m;
            for (int i = m - 1; i >= 0; i--) {

                // System.out.println("" +Math.abs(A.get(i, i)));
                if (!(Math.abs(A.get(i, i)) > 0.0001)) {
                    iSearchMax = i;
                    break;
                }
                iSearchMax = i;
                ;
            }

            return iSearchMax;

        }

        static class GolubKahan {
            static Mat GKsvdStep(Mat Aii) {

                // the matrix must be 2x2 ever
                int ir = Math.max(Aii.r - 2, 0);
                int iw = Math.max(Aii.r - 3, 0);
                // Mat newB = Aii.getSubMatr(Aii.r-2, Aii.c, Aii.r-3, Aii.r);
                Mat newB = Aii.getSubMatr(ir, Aii.c, iw, Aii.r);
                Mat dotBxA = Matrix.AxB(newB.cloneDeepMatrix().t(), newB);
                ;
                // newB.print();
                // dotBxA.print();
                // newB.print();
                // extract eigen values.
                // the next proceed is wilkinson shift
                Vec2d eiglamb = Matrix.eigenValues2x2(dotBxA);
                // double C22= newB.get(newB.r-1, newB.c-1);
                double C22 = dotBxA.get(1, 1);
                double a = Math.abs(eiglamb.x - C22);
                double b = Math.abs(eiglamb.y - C22);
                double mu;
                if (a < b) {
                    mu = eiglamb.x;
                } else {
                    mu = eiglamb.y;
                }
                double y = Aii.get(0, 0) * Aii.get(0, 0) - mu;
                double z = Aii.get(0, 0) * Aii.get(0, 1);

                // Aii.print();

                for (int ik = 0; ik < Aii.c - 1; ik++) {
                    Vec2d CosSin = QRExplicitShift.GivensRotationVec2d(y, z);
                    int ik0 = Math.max(ik - 1, 0);
                    Mat gMat = new Mat(new double[] { CosSin.x, CosSin.y, -CosSin.y, CosSin.x }, 2, 2);
                    Mat A32 = Aii.getSubMatr(ik, ik + 2, ik0, ik + 2);
                    // A32.print();
                    Mat tt = Matrix.AxB(A32, gMat);
                    // tt.print();
                    // mergeMat2(final int fromi,final int fromj,final int toi,final int toj, final
                    // Mat Amn){
                    Aii.mergeMat2(ik, ik0, ik + 2, ik + 2, tt);
                    y = Aii.get(ik, ik);
                    z = Aii.get(ik + 1, ik);
                    CosSin = QRExplicitShift.GivensRotationVec2d(y, z);

                    int ic = Math.min(Aii.r, ik + 3);
                    A32 = Aii.getSubMatr(ik, ic, ik, ik + 2);
                    // A32.print();
                    gMat = new Mat(new double[] { CosSin.x, CosSin.y, -CosSin.y, CosSin.x }, 2, 2);

                    tt = Matrix.AxB(gMat.t(), A32);

                    Aii.mergeMat2(ik, ik, ic, ik + 2, tt);
                    // tt.print();

                    // Aii.print();
                    y = Aii.get(ik, ik + 1);
                    z = Aii.get(ik, ik + 2);
                    // System.out.println(y + " "+ z);
                    continue;
                }

                return Aii;
            }
        };

        static void SVDMain() {

            Mat A = Matrix.createMatrixFromString(" 1.8045   -1.3270   -1.0516    0.5894;" +
                    "-0.7231   -1.4410    0.3975   -0.0628;" +
                    "      0.5265    0.4018   -0.7519   -2.0220;" +
                    "-0.2603    1.4702    1.5163   -0.9821;" +
                    "0.6001   -0.3268   -0.0326    0.6125;" +
                    "0.5939    0.8123    1.6360   -0.0549;" +
                    "-2.1860    0.5455   -0.4251   -1.1187 ;");
            // A.print();
            Mat A7x7 = Matrix.createMatrixFromString(
                    "0.2704   -0.4099    0.6527   -0.0810   -0.0627   -0.1973   -2.2033;" +
                            "-0.6528   -0.7113   -0.7343    0.5409    0.4489    0.4056   -0.5712;" +
                            " 0.4772    0.0614    0.5406   -1.2626   -0.3633   -1.4193    0.2140;" +
                            "-0.0713   -1.8461    0.9758    1.1104   -1.0206   -0.7294    0.9424;" +
                            "-0.9383   -0.3983   -0.1569   -0.9896   -3.0730    1.1473    0.0937;" +
                            " 0.1614   -0.5435    0.2778   -1.8288    0.6263    0.5979   -1.1223;" +
                            "-0.2682   -0.9119    0.6395    1.3845   -0.2867   -1.2813    0.3062 ;"

            );
            BidiagonalizationHouseholder.Householder(A7x7);

            /*
             * 
             * "-1.3499   -0.2050         0         0         0;"+
             * "0   -0.1241   -1.2075         0         0;"+
             * "0         0    0.7172   -0.3034         0;"+
             * "0         0         0    0.2939   -0.8095;"+
             * "0         0         0         0   -2.9443;"
             */

            Mat Aii = Matrix.createMatrixFromString(
                    "-1.3499   -0.2050         0         0         0;" +
                            "0   -0.1241   -1.2075         0         0;" +
                            "0         0    0.7172   -0.3034         0;" +
                            "0         0         0    0.2939   -0.8095;" +
                            "0         0         0         0   -2.9443;"

            );

            boolean bte = false;

            Mat etest = new Mat(new double[] {
                    2.41, .042,
                    .042, .11
            }, 2, 2);
            Vec2d eigvalues = Matrix.eigenValues2x2(etest);

            // test
            // int ii = searchReduceMatrix(Aii);
            // for(int i = Aii.r -1 ; i> 0;i--){

            // Mat Acloneii = Aii.cloneDeepMatrix();
            // Acloneii.set(i-1, i, 0);
            // //Acloneii.print();
            // int id = searchReduceMatrix(Acloneii);
            // if(i==id){
            // System.out.println("OK : " + id);
            // }
            // int iaddas=01010;

            // }

            // test
            // int itest=0;
            // int iplus1test=itest+1;
            // Aii.set(itest, itest, 0);
            // Aii.set(itest,iplus1test, 0);
            // // Aii.print();
            // int ip1 = searchSmallestSuperDiagonal(Aii);
            // int i = searchSmallestDiagonal(Aii);
            // boolean b0 = ip1==iplus1test;
            // boolean b1 = i==itest;
            // if(b0 && b1){
            // System.out.println("ok");
            // }

            int iinewdims = searchReduceMatrix(Aii);
            int ip1 = searchSmallestSuperDiagonal(Aii);
            int i = searchSmallestDiagonal(Aii);

            clearConsole();
            Aii.print();
            // Mat newA = Aii.getSubMatr(ip1, Aii.c, i, Aii.r);
            Mat newA = Aii.getSubMatr(0, Aii.c, i, Aii.r);

            i = Math.max(0, i - 2);
            // ip1 =Math.max(1, ip1-2);
            ip1 = Math.max(0, ip1 - 2);
            Mat newAii = GolubKahan.GKsvdStep(Aii);
            newAii.print();

            // +tengo que quitar los 0 en la superdiagonal
            // cuando la matriz tiene 0 en la sudiagonal corto la matrix
            // donde comienza la subdiagonal donde hay 0
            // +el algorit en matlab da un paso mas...quizas por que ve un paso un 0 mas
            // preciso
            // la cuestion es que debe la matrix ser una diagonal ... para mi
            // iter = 1;

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            ip1 = Math.max(0, ip1 - 2);

            newA = newAii.getSubMatr(0, Aii.c, i, Aii.r);
            // newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            // ip1 =Math.max(0, ip1-2);

            newA = newAii.getSubMatr(0, ip1, i, ip1);
            newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();
            newA.print();

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            // ip1 =Math.max(0, ip1-2);

            newA = newAii.getSubMatr(0, ip1, i, ip1);
            newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            // ip1 =Math.max(0, ip1-2);

            newA = newAii.getSubMatr(0, ip1, i, ip1);
            newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            // ip1 =Math.max(0, ip1-2);

            newA = newAii.getSubMatr(0, ip1, i, ip1);
            newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();

            ip1 = searchSmallestSuperDiagonal(newAii);

            i = searchSmallestDiagonal(newAii);
            i = Math.max(0, i - 2);
            // ip1 =Math.max(0, ip1-2);

            newA = newAii.getSubMatr(0, ip1, i, ip1);
            newA.print();
            newAii = GolubKahan.GKsvdStep(newA);
            newAii.print();

            // end GKsvdStep
            clearConsole();

            // for(int ik = 0; ik< Aii.c-1; ik++){
            // // Aii.getSubMatr(startcolumn, endcolumn, startrow, endrow)
            // // recorre la diagoal y va tomando la matrix sumando 2 coliumnas
            // // y 2 rows a lo largo de l a diagonal
            // int ic= Math.min(Aii.r, ik+3);
            // Mat A32 = Aii.getSubMatr( ik, ic,ik , ik+2);

            // A32.print();
            // Mat v = new Mat(new double[]{1,10,10,10}, 2,2);
            // Mat tt= Matrix.AxB(v, A32);
            // }

            // for(int ik = 0; ik< Aii.c-2; ik++){
            // double[] gvs = QRExplicitShift.GivensRotation(y, z);
            // double c = gvs[0];
            // double s = gvs[1];
            // Mat cs = new Mat(new double[]{c,s,-s,c},2,2);
            // int ikm1 = Math.max(0, ik+1);
            // Mat A32 = Aii.getSubMatr(ikm1 , ik+3, ik, ik+3);

            // Matrix.AxB(A32, cs);
            // A32.print();

            // }

        }
    }

    static class CholeskyFactorization {
        CholeskyFactorization() {
        }

        static class CholeskyResult {
            Mat L; // A = LL`
            Mat R; // A = R`R
        }

        static CholeskyResult CholeskyFactorization_BlockIterative(Mat A, int rsizeBlock) {
            assert (A.r == A.c);
            assert ((A.r % rsizeBlock) == 0); // no residual
            int r = (A.r % rsizeBlock);

            int nTilesCols = A.r / rsizeBlock;
            int nTilesRows = A.r / rsizeBlock;
            A.print();

            for (int j = 0; j < nTilesCols; j++) {
                int startCol = j * rsizeBlock;
                int endCol = (j + 1) * rsizeBlock;
                for (int i = j; i < nTilesRows; i++) {
                    int startRow = i * rsizeBlock;
                    int endRow = (i + 1) * rsizeBlock;
                    Mat S = A.getSubMatr(startRow, endRow, startCol, endCol);
                    S.print();
                    // System.out.println(startCol +" " +endCol +" "+ startRow +" "+ endRow);

                    if (j > 0) {
                        clearConsole();
                        A.print();
                        for (int k = 0; k < j; k++) {
                            int kstartrow = k * rsizeBlock;
                            int kendrow = (k + 1) * rsizeBlock;
                            Mat Sp = A.getSubMatr(startCol, endCol, kstartrow, kendrow);
                            Sp.print();

                        }

                    }

                    if (i == j) {
                        Mat Chols = A.getSubMatr(startCol, endCol, startCol, endCol);
                        Chols.print();
                    }
                }

            }

            return new CholeskyResult();

        }

        // column version of Chol
        static CholeskyResult CholeskyFactorization_CholeskyBanachiewicz(Mat A) {

            clearConsole();
            A.print();
            // test A if it`s a pd o spd
            // check if it is square
            // otherwise we will see...
            int c = A.c;
            // the scan is columnwise.
            // run using the diagonal as reference. mental note
            // update the same matrix while we compute the results
            double a00 = Math.sqrt(A.get(0, 0));
            // A.set(0, 0, a00);;
            for (int i = 1; i < c; i++) {

                // for the last update
                double aii = A.get(i, i);
                Mat v = new Mat(1, i);

                for (int ii = 0; ii < i; ii++) { // este el vector 'horizontal'
                    double vik = A.get(i, ii);
                    v.set(0, ii, vik);
                }

                // aqui llega la submatrix
                Mat subMat = new Mat(A.r - i - 1, i);
                subMat.zeros().print();
                int nr = A.r - i;
                int nc = i;
                // gfil the sub matrix...
                // the matrix could be multiply b the vector 'hor'
                int startr = A.r - nr;
                int endr = A.c - 1;
                int startc = 0;
                int endc = i;

                for (int ir = startr + 1; ir < endr + 1; ir++) {
                    for (int ic = startc; ic < endc; ic++) {
                        // change coords from submat to original mat
                        // System.out.println(" " + A.get(ir, ic));
                        // System.out.println( ir +" "+ ic+" "+ A.get(ir, ic));
                        double dd = A.get(ir, ic);
                        subMat.set((ir - startr - 1), ic, dd);

                        // System.out.println("newcoord: " + (ir-startr-1) +" "+ ic);
                    }
                }
                clearConsole();
                subMat.print();
                v.print();
                Mat newVector = new Mat(1, subMat.r);

                // A*x

                for (int ics = 0; ics < subMat.r; ics++) {

                    double acc = 0;

                    for (int irs = 0; irs < subMat.c; irs++) {
                        double vsca = v.get(0, irs);
                        double arc = subMat.get(ics, irs);
                        System.out.println(" " + arc);
                        acc += arc * vsca;

                    }
                    newVector.set(0, ics, acc);

                }
                newVector.print();
                v.print();

                // v -v
                // Arc-(Arc*v)
                Mat newVectorSubs = new Mat(1, subMat.r);
                newVectorSubs = newVectorSubs.zeros();
                for (int isui = 0; isui < subMat.r; isui++) {
                    // A(c+1:n, c)
                    double aci = A.get(i + isui + 1, i);
                    System.out.println(aci);
                    ;
                    double vnewc = newVector.get(0, isui);
                    double resp = aci - vnewc;
                    newVectorSubs.set(0, isui, resp);
                }
                // vector substraction
                newVectorSubs.print();
                for (int isui = 0; isui < newVectorSubs.c; isui++) {
                    double a = newVectorSubs.get(0, isui);
                    newVectorSubs.set(0, isui, a / aii);

                }

                newVectorSubs.print();
                // update at
                // A(c+1:n, c) := (A(c+1:n, c)-blabla)/aii
                for (int isui = 0; isui < subMat.r; isui++) {
                    double vvupdate = newVectorSubs.get(0, isui);
                    A.set(i + isui + 1, i, vvupdate);

                }
                A.print();
                // v.print();
                // queda la ultima y primera

            }

            return new CholeskyResult();

        }

    }

    static class QuadraticSolver {
        static Vec2d Quadratic(double A, double B, double C) {
            double discr = B * B - 4.0 * A * C;
            if (discr <= 0) {
                return new Vec2d(0, 1);
            }
            ;
            double root = Math.sqrt(discr);
            double q;
            double l0, l1;
            if (B < 0) {
                q = -.5f * (B - root);
            } else {
                q = -.5f * (B + root);
            }
            l0 = q / A;
            l1 = C / q;
            if (l0 > l1) {
                double temp = l0;
                l0 = l1;
                l1 = temp;
            }
            return new Vec2d(l0, l1);
        }

    }

    /**
     * LU fact
     * 
     * 
     * 
     * 
     * 
     * 
     */

    static class LUFactoriation {
        LUFactoriation() {
        }

        static class LUResult {
            LUResult() {
            }

            LUResult(Mat A) {

                Mat triA = A.tril(-1);
                Mat idMat = Mat.eyes(triA.r, triA.c);
                Mat L = Mat.add(idMat, triA);
                Mat U = A.triu(-1);

                this.L = L;
                this.U = U;
            }

            Mat L;
            Mat U;
        }

        /*
         * file:///C:/Users/cmfdez/Desktop/CODE/reacttypescript0/server2/javashit/
         * PdftryMaven/cmf-pdf/src/main/java/cmf/colors/math420-UPS-spring-2014-reid-LU-
         * pivoting.pdf
         */
        static LUResult LUOuterProductPartialPivoting(Mat A) {

            Mat perAlu0;
            Mat perAlu1;
            for (int k = 0; k < A.r - 1; k++) {
                // row, column
                Vector2i rowcolumMaxElement = A.maxElementSubMatrix(k, k, A.r, A.c);
                perAlu0 = A.permuteByRow(new Vector2i(k, rowcolumMaxElement.x));
                perAlu1 = perAlu0.permuteByColumn(new Vector2i(rowcolumMaxElement.y, k));
                A = LUOuterProduct_SolverCP(A, k);
                A.print();

            }
            return new LUResult(A);

        }

        static Mat LUOuterProduct_SolverCP(Mat A, int k) {
            assert (A.r == A.c);
            int i = k;
            int n = A.r;
            double aii = A.get(i, i);
            int siC = n - i - 1;
            Mat Ac = new Mat(siC, 1);
            Mat Ar = new Mat(1, siC);
            for (int jj = i + 1; jj < n; jj++) {
                double ajjn = A.get(jj, i) / aii;
                A.set(jj, i, ajjn);
            }
            // A.print();
            for (int jj = i + 1; jj < n; jj++) {
                double dd = A.get(jj, i);

                Ac.set(jj - i - 1, 0, dd);

                double dij = A.get(i, jj);
                Ar.set(0, jj - i - 1, dij);

            }

            Mat Aouter = Mat.outerProduct(Ac, Ar);

            // substraction matrix per component
            for (int jj = i + 1; jj < n; jj++) {
                for (int ii = i + 1; ii < n; ii++) {
                    // change coordiantes to `relative` coordinates
                    // jj-i-1;
                    // ii-i-1;
                    double aouterij = Aouter.get(jj - i - 1, ii - i - 1);
                    double aij = A.get(jj, ii);
                    double newaij = aij - aouterij;
                    A.set(jj, ii, newaij);

                }

            }
            A.print();

            return A;
        }

        static LUResult LUOuterProduct(Mat A) {

            assert (A.r == A.c);
            int n = A.r;
            for (int i = 0; i < n - 1; i++) {
                clearConsole();
                double aii = A.get(i, i);
                int siC = n - i - 1;
                Mat Ac = new Mat(siC, 1);
                Mat Ar = new Mat(1, siC);

                for (int jj = i + 1; jj < n; jj++) {
                    double ajjn = A.get(jj, i) / aii;
                    A.set(jj, i, ajjn);
                }
                A.print();
                for (int jj = i + 1; jj < n; jj++) {
                    double dd = A.get(jj, i);

                    Ac.set(jj - i - 1, 0, dd);

                    double dij = A.get(i, jj);
                    Ar.set(0, jj - i - 1, dij);

                }
                Mat Aouter = Mat.outerProduct(Ac, Ar);
                Aouter.print();
                Ac.print();
                A.print();
                Ar.print();

                // substraction matrix per component
                for (int jj = i + 1; jj < n; jj++) {
                    for (int ii = i + 1; ii < n; ii++) {
                        // change coordiantes to `relative` coordinates
                        // jj-i-1;
                        // ii-i-1;
                        double aouterij = Aouter.get(jj - i - 1, ii - i - 1);
                        double aij = A.get(jj, ii);
                        double newaij = aij - aouterij;
                        A.set(jj, ii, newaij);

                    }

                }
                A.print();

            }
            clearConsole();
            // A.print();
            Mat triA = A.tril(-1);
            Mat idMat = Mat.eyes(triA.r, triA.c);
            Mat L = Mat.add(idMat, triA);
            Mat U = A.triu(-1);
            LUResult res = new LUResult();
            res.L = L;
            res.U = U;
            // L.print();
            // U.print();
            return res;

        }

    }

    static void clearConsole() {
        System.out.print("\033[H\033[2J");
        System.out.flush();
    }

    static class HouseholderVectorData {
        Mat v;
        double d;

        HouseholderVectorData(final Mat v, final double d) {
            this.d = d;
            this.v = v;
        }

        void print() {

            System.out.println("");
            this.v.print();
            System.out.println("beta:" + this.d + " ");

        }

    }

    /*
     * [c, s]*[a;b]
     */
    public static Vec2d GivensVector(double a, double b) {
        double c, s;
        if (b == 0) {
            c = 1;
            s = 0;
        } else {
            if (Math.abs(b) > Math.abs(a)) {
                double tau = -a / b;
                s = 1.0 / Math.sqrt(1.0 + tau * tau);
                c = s * tau;
            } else {
                double tau = -b / a;
                c = 1.0 / Math.sqrt(1.0 + tau * tau);
                s = c * tau;

            }
        }
        Vec2d res = new Vec2d(c, s);
        return res;

    }

    public static HouseholderVectorData HouseholderVector(Mat x) {
        int length = x.length();
        double sigma = 0;
        Mat v = x.zeros();
        v.set(0, 0, 1.0);
        for (int i = 1; i < v.r; i++) {
            double dd = x.get(i, 0);
            v.set(i, 0, dd);
        }
        for (int i = 1; i < length; i++) {
            sigma += x.data[i] * x.data[i];
        }
        double beta = 0;
        if (sigma == 0 && x.data[0] >= 1.0) {
            beta = 0;

        } else if (sigma == 0 && x.data[0] < 0.0) {
            beta = -2;
        } else {
            double mu = Math.sqrt(sigma + x.data[0] * x.data[0]);
            if (x.data[0] < 0.0) {
                v.data[0] = x.data[0] - mu;
            } else {
                v.data[0] = -sigma / (x.data[0] + mu);
            }
            beta = (2.0 * v.data[0] * v.data[0]) / (sigma + v.data[0] * v.data[0]);
            v.div(v.data[0]);
        }
        return new HouseholderVectorData(v, beta);
    }

    public static double Dot_GivensQR(Mat rowmat, Mat columnmat) {
        int o = rowmat.r;
        double ret = 0;
        for (int i = 0; i < o; i++) {
            ret += rowmat.get(0, i) * columnmat.get(i, 0);
        }
        return ret;

    }

    public static void GivensQR(Mat A) {
        int ncolumn = A.c;
        int nrows = A.r;

        double a = A.get(0, 0);
        double b = A.get(0, 2);
        // Vec2d v = GivensVector(.82, .37);
        int debuugId = 0;

        for (int icol = 0; icol < ncolumn - 1; icol++) {
            int micol = ncolumn - icol;
            debuugId++;
            clearConsole();
            // System.out.println(micol);
            for (int ir = nrows - 1; ir > icol; ir--) {
                debuugId++;
                int ir_1 = ir - 1;
                System.out.println(ir_1 + " " + icol);
                System.out.println(ir + " " + icol);

                Mat Aux = new Mat(2, micol);

                double d1v = A.get(ir, icol);
                double d0v = A.get(ir_1, icol);
                Vec2d v2s = GivensVector(d0v, d1v);
                Mat rotOpTranspose = new Mat(new double[] {
                        v2s.x, -v2s.y,
                        v2s.y, v2s.x
                }, 2, 2);
                rotOpTranspose.print();

                // get the sub matrix
                for (int ic = icol; ic < ncolumn; ic++) {

                    double d1 = A.get(ir, ic);
                    double d0 = A.get(ir_1, ic);

                    // calculo la dim uy hago una translacion afin
                    int cc = ncolumn - micol;
                    int nco = ic - cc;

                    Aux.set(0, nco, d0);
                    Aux.set(1, nco, d1);
                    Aux.print();
                }

                Mat matUpdateMatr = Aux.zeros();

                // csrow.print();
                // rotate using givens operator

                clearConsole();
                for (int irowsaux = 0; irowsaux < 2; irowsaux++) {
                    Mat csrow = rotOpTranspose.getRow(irowsaux);
                    for (int i = 0; i < Aux.c; i++) { // columns for matrix aux

                        Mat auxcolum = Aux.getColumn(i);
                        csrow.print();
                        auxcolum.print();

                        double ret = Dot_GivensQR(csrow, auxcolum);
                        // System.out.println( irowsaux +" "+ i +" "+ ret);
                        matUpdateMatr.set(irowsaux, i, ret);
                        matUpdateMatr.print();

                    }
                }
                clearConsole(); // update the matrix rotated A

                matUpdateMatr.print();
                A.print();
                // update the new matrix A with the rotatiion done
                // this is the inverse optaration to get sub mattrix
                if (debuugId == 5) {
                    System.out.print("id");
                }
                for (int ic = icol; ic < ncolumn; ic++) {
                    // tra
                    int cc = ncolumn - micol;
                    int nco = ic - cc;
                    double d1 = matUpdateMatr.get(0, nco);
                    double d0 = matUpdateMatr.get(1, nco);
                    A.set(ir, ic, d0);
                    A.set(ir_1, ic, d1);
                    A.print();

                }
                // queda hacer la matrix q si no nofunciona nada!

            }
        }

    }

    /*
     * 0.423, 0.327, -1.322, 0.350,
     * -1.670 ,1.083, 0.925 , 1.250,
     * 0.472 ,1.006 , 0.000, 0.930,
     * -1.213, -0.651, -0.055, 0.240,
     * 0.066, 0.257, 0.911, -0.690,
     * 0.652, -0.944, 0.595, -0.652,
     */
    public static void HouseholderQR(Mat A) {

        Mat Aones = Mat.ones(A.r, A.c);
        Aones = Aones.triu(0);
        A.print();

        int c = A.c;
        for (int i = 0; i < c; i++) {

            // [v,beta] = House(A(k+1:n,k));
            // A(k+1:n,k:n) = A(k+1:n,k:n) - (beta*v)*(v'*A(k+1:n,k:n));
            // A(:,k+1:n) = A(:,k+1:n) - (A(:,k+1:n)*v)*(beta*v)';
            // A(k+2:n,k) = v(2:n-k);

            Mat Ac = A.getColumn(i);

            // Mat houseX = A.getColumnFromNToM(i, i, A.r);6
            Mat houseX = A.getRowFromNToM(i, i + 1, A.c);
            houseX.print();
            Mat Amn = A.getSubMatr(i, A.r, i + 1, A.c);
            Amn.print();

            clearConsole();
            // [v,beta] = House(A(k+1:n,k));
            houseX = houseX.t();
            // HouseholderVector la fn solo admite row columns. por eso despues se tengo que
            // volver a transponer,,,trabajo absurdo

            HouseholderVectorData houseData = HouseholderVector(houseX);
            Mat vHouseHolderNorm = houseData.v;
            double beta = houseData.d;

            // 1. A(k+1:n,k:n) = A(k+1:n,k:n) - (beta*v)*(v'*A(k+1:n,k:n));
            // vHouseHolderNorm=vHouseHolderNorm.t();
            vHouseHolderNorm.print();

            // (v'*A(k+1:n,k:n));
            Mat v = Mat.multVectorLeftByMatrix(vHouseHolderNorm, Amn);
            v.print();

            // (beta*v)
            vHouseHolderNorm.mult(beta);
            vHouseHolderNorm.print();
            // v. hay que transpnerla absurdo
            // (beta*v)*(v'*A(k+1:n,k:n)
            Mat reflDual = Mat.outerProduct(vHouseHolderNorm, v.t());

            reflDual.print();
            // A(k+1:n,k:n) = A(k+1:n,k:n) - (beta*v)*(v'*A(k+1:n,k:n));
            Amn.sub(reflDual);
            Amn.print();
            A.mergeMat(i, i + 1, A.r, A.c, Amn);

            Mat AmnT = A.getSubMatr(i + 1, A.r, 0, A.c);
            AmnT.print();
            AmnT.print();
            // A(:,k+1:n)*v
            // test
            Mat vnew = AmnT.multMatrixRightVector(A, v);
            // toca hace el final de todo esto
            // rep
            // 2. A(:,k+1:n) = A(:,k+1:n) - (A(:,k+1:n)*v)*(beta*v)'
            // A(k+2:n,k) = v(2:n-k);
            // A.print();

        }
        clearConsole();

    }

    public static void Householder(Mat A) {

        Mat Aones = Mat.ones(A.r, A.c);
        Aones = Aones.triu(0);
        Aones.print();

        int c = A.c;
        for (int i = 0; i < c; i++) {

            Mat Ac = A.getColumn(i);

            Mat houseX = A.getColumnFromNToM(i, i, A.r);
            houseX.zeros();
            Mat Amn = A.getSubMatr(i, A.r, i, A.c);
            Amn.print();

            clearConsole();

            HouseholderVectorData houseData = HouseholderVector(houseX);
            Mat vHouseHolderNorm = houseData.v;
            double beta = houseData.d;

            vHouseHolderNorm.print();

            Mat v = Mat.multVectorLeftByMatrix(vHouseHolderNorm, Amn);
            v.print();
            vHouseHolderNorm.mult(beta);
            vHouseHolderNorm.print();
            Mat reflDual = Mat.outerProduct(vHouseHolderNorm, v);
            reflDual.print();
            Amn.sub(reflDual);
            Amn.print();
            A.mergeMat(i, i, A.c, A.r, Amn);
            A.print();

        }
        clearConsole();

    }

    // http://home.apache.org/~luc/commons-math-3.6-RC2-site/jacoco/org.apache.commons.math3.util/Precision.java.html
    static class Arnolid_MGS {

        static class ResultArnolid_MGS {
            MatDouble Vdouble;
            MatDouble Hdouble;
            Mat V;
            Mat H;

            ResultArnolid_MGS() {
            }

            ResultArnolid_MGS(Mat V, Mat H) {
                this.V = V;
                this.H = H;
            }

            ResultArnolid_MGS(MatDouble Vd, MatDouble H) {
                this.Vdouble = Vd;
                this.Hdouble = H;
            }
        }

        /*
         * https://arxiv.org/pdf/1703.10440.pdf
         */
        public static ResultArnolid_MGS Arnoldi_MGS(MatDouble A, MatDouble r0, int restartdim) {
            int n = A.r;
            int m = A.c;
            MatDouble V = new MatDouble(n, restartdim + 1);
            V.zero();

            MatDouble H = new MatDouble(restartdim + 1, restartdim);
            H.zero();

            Double beta0 = Matrix.norm(r0, NORM.l2);
            r0.div(beta0);
            r0.print();

            for (int i = 0; i < V.r; i++) {
                V.set(i, 0, r0.get(i, 0));
            }

            V.print(15);
            clearConsole();
            for (int j = 0; j < V.c; j++) {
                if (j == 4) {

                    System.out.println("");
                }

                // mult A by v where v is in V
                MatDouble v = V.getColumn(j);
                MatDouble w = Matrix.Axmult(A, v);
                // w.print();
                // project w in V and the dot product is saved in H(i, j)
                for (int ii = 0; ii <= j; ii++) {
                    MatDouble vp = (MatDouble) V.getColumn(ii);
                    //
                    Double wvdot = Matrix.dot(w, vp);
                    H.set(ii, j, wvdot);
                    // H.print();
                    vp.mult(wvdot);
                    // vp.print();
                    w.sub(vp);
                    // w.print();
                }
                Double auxHip1i = Matrix.norm(w, NORM.l2);
                H.set(j + 1, j, auxHip1i);
                // H.print();
                // here, the normalization process has finished.
                // we could not reach other krylov vector because it is not possible find other
                // zero
                if (auxHip1i == 0) {
                    break;
                }
                // V(:, j) = w / H(j+1, j);
                w.print(25);
                Double midot = H.get(j + 1, j);

                System.out.printf("%.25f", midot);

                w.div(auxHip1i);
                // w.print();
                // w.print();
                // update column V(:, j) = w / H(j+1, j);
                for (int ui = 0; ui < V.r; ui++) {
                    V.set(ui, j + 1, w.get(0, ui));
                }
                // clearConsole();
                // V.print();
                // H.print();

            }

            return new ResultArnolid_MGS(A, r0);
        }

        public static ResultArnolid_MGS Arnolid_MGS(Mat A, Mat r0, int restartdim) {
            int n = A.r;
            int m = A.c;
            A.print();
            r0.print();

            Mat V = new Mat(n, restartdim + 1);
            V.zeros();
            Mat H = new Mat(restartdim + 1, restartdim);
            H.zeros();
            double beta0 = Matrix.norm(r0, NORM.l2);
            r0.div(beta0);

            // update the first residue
            for (int i = 0; i < V.r; i++) {
                V.set(i, 0, r0.get(i, 0));
            }

            V.print();

            // loop over columns...
            for (int j = 0; j < V.c; j++) {
                if (j == 4) {

                    System.out.println("");
                }

                // mult A by v where v is in V
                Mat v = V.getColumn(j);
                Mat w = Matrix.Axmult(A, v);
                w.print();
                // project w in V and the dot product is saved in H(i, j)
                for (int ii = 0; ii <= j; ii++) {
                    Mat vp = V.getColumn(ii);
                    //
                    Double wvdot = Matrix.dot(w, vp);
                    H.set(ii, j, wvdot);
                    H.print();
                    vp.mult(wvdot);
                    // vp.print();
                    w.sub(vp);
                    w.print();
                }
                Double auxHip1i = Matrix.norm(w, NORM.l2);
                H.set(j + 1, j, auxHip1i);
                H.print();
                // here, the normalization process has finished.
                // we could not reach other krylov vector because it is not possible find other
                // zero
                if (auxHip1i == 0) {
                    break;
                }
                // V(:, j) = w / H(j+1, j);
                w.div(auxHip1i);
                // w.print();
                // update column V(:, j) = w / H(j+1, j);
                for (int ui = 0; ui < V.r; ui++) {
                    V.set(ui, j + 1, w.get(0, ui));
                }
                clearConsole();
                V.print();
                H.print();

            }

            return new ResultArnolid_MGS(V, H);

        }

    }

    /*
     * Efficient implementations of the modifiedGram-Schmidt orthogonalization with
     * anon-standard inner product
     * https://arxiv.org/pdf/1703.10440.pdf
     */
    static class MGS {

        static class MGS_Result<M> {
            M Q;
            M R;

            MGS_Result() {
            }

            MGS_Result(M Q, M R) {
                this.Q = Q;
                this.R = R;
            }
        }

        static class MGS_ResultDouble extends MGS_Result<MatDouble> {

            MGS_ResultDouble() {
            }

            MGS_ResultDouble(MatDouble Q, MatDouble R) {
                super(Q, R);
            }
        }

        static class MGS_ResultMat extends MGS_Result<Mat> {

            MGS_ResultMat() {
            }

            MGS_ResultMat(Mat Q, Mat R) {
                super(Q, R);
            }
        }

        public static MGS_ResultDouble MGS(MatDouble A) {

            MatDouble Q = A.zeros();
            MatDouble R = A.zeros();

            for (int i = 0; i < A.c; i++) {

                MatDouble c0 = A.getColumn(i);// .norm2();
                Double r0 = Matrix.norm(c0, NORM.l2);

                R.set(i, i, r0);
                R.print();
                MatDouble Acolp = A.getColumn(i);
                Acolp.print();
                Acolp.div(r0);
                Acolp.print();
                Q.setColumn(i, Acolp);
                Q.print();
                MatDouble q = Q.getColumn(i);
                q.print();

                for (int j = i + 1; j < A.r; j++) {
                    MatDouble Ac = A.getColumn(j);

                    Double rij = Matrix.dot(Ac, q);
                    R.set(i, j, rij);

                    // Ac.print();
                }
                MatDouble Rc = R.getRow(i);
                MatDouble Rc1 = R.getRow(i, i + 1, R.c);
                Rc.print();
                Rc1.print();
                MatDouble nM = Matrix.outerProduct(q, Rc1);
                nM.print();

                // for(int j = i+1 ;j< A.r; j++){
                // MatDouble Rc = R.getRow(i);
                // Rc.print();

                // }

                MatDouble Apr = A.getSubMatr(i + 1, A.c, 0, A.r);
                MatDouble Anew = Matrix.subs(Apr, nM);
                Anew.print();
                R.print();
                for (int ic = i + 1; ic < A.c; ic++) {
                    int newc = ic - i - 1;
                    MatDouble columnUpdate = Anew.getColumn(newc);
                    A.setColumn(ic, columnUpdate);

                }
                A.print();

            }

            return new MGS.MGS_ResultDouble(Q, R);
        }

        public static void MGS(Mat A) {

            Mat Q = A.zeros();
            Mat R = A.zeros();
            double r0 = A.getColumn(0).norm2();
            R.set(0, 0, r0);
            R.print();
            Mat Acolp = A.getColumn(0);
            Acolp.div(r0);
            Acolp.print();

            Q.setColumn(0, Acolp);
            Q.print();

            clearConsole();

            for (int k = 1; k < 3; k++) {
                // int k=1;
                Mat Ak = A.getColumn(k);
                for (int kk = 0; kk < k; kk++) {
                    Mat Qc = Q.getColumn(kk);
                    double d = Mat.dot(Ak, Qc);
                    R.set(k, kk, d);

                }
                R.print();
                Mat z = new Mat(3, 1);

                for (int j = 0; j < k; j++) {
                    Mat qj = Q.getColumn(j);
                    double r = R.get(k, j);
                    qj.mult(r);

                    /*
                     * 
                     * nz= z.norm2();
                     * R.set(k, k, nz);
                     */
                    z = z.add(qj);
                }
                z = Mat.subs(Ak, z);
                z.print();
                double nz = z.norm2();
                R.set(k, k, nz);

                z.div(nz);
                z.print();
                R.print();
                Q.setColumn(k, z);
                Q.print();

                clearConsole();

            }

            return;

        }

    }

    public static void MainSVDTest() {

        SVDGolubReinsch.SVDMain();

        Mat AbyA = new Mat(new double[] { 0.7694, -0.0933, -1.1880, 0.5017, 1.3782,
                -0.0933, 2.8459, -0.0846, -0.7585, 0.4862,
                -1.1880, -0.0846, -0.5055, 0.2271, 0.0253,
                0.5017, -0.7585, 0.2271, 0.4041, 0.5273,
                1.3782, 0.4862, 0.0253, 0.5273, 2.7909 }, 5, 5);

        // AbyA.print();

        // https://github.com/eeewxj/MATLAB/blob/master/%E6%95%B0%E5%80%BC%E5%88%86%E6%9E%90/jacobi_svd.m

        double pnorm1 = Matrix.norm(AbyA, Matrix.NORM.l1);
        double pnorm2 = Matrix.norm(AbyA, Matrix.NORM.l2);
        double pnormInf = Matrix.norm(AbyA, Matrix.NORM.Infinity);
        double pnorm = Matrix.norm(AbyA, Matrix.NORM.Frobenius);
        // JacobiEigen.JacobiEigenResult jeigenResult = JacobiEigen.JacobiEigen(AbyA);
        JacobiEigen.JacobiClassicSVDEigen(AbyA);

        Mat mm = new Mat(new double[] { 5, 1, 3, 4, 2, 7, 1 }, 1, 7);

        // Mat ddd= mm.sortVector();
        /// ddd.print();

    }

    public static void MatrixMain() {

        MainSVDTest();

        Mat m = new Mat(new double[] {
                1, 2, 3,
                4, 5, 6,
                7, 8, 9

        }, 3, 3);
        {
            String AstrBicg1Bicgstab = "5.2010   -1.3320   -2.9380    3.0750  -13.3200;" +
                    "-0.2000   -7.1450   -8.4790  -12.5710  -23.2990;" +
                    "-0.3480   13.5140  -11.2010   -8.6550  -14.4910;" +
                    "-7.9820   -2.2480   25.2600   -1.7650    3.3350;" +
                    "10.1870   -5.8900   16.5550    7.9140    3.9140;";

            String bstrBicg = "4.4350;7.5150;9.0940;3.7330;1.1630";

            MatDouble ABicgstab = Matrix.createMatrixDoubleFromString(AstrBicg1Bicgstab);
            MatDouble bBicgstab = Matrix.createMatrixDoubleFromString(bstrBicg);
            Krylov.BiCGStabilization.BiCGStabilizationResult bCgStabilizationResult = Krylov.BiCGStabilization
                    .BiCGStabilization(ABicgstab, bBicgstab);
            MatDouble br = Ax(ABicgstab, bCgStabilizationResult.x);
            br.print();

        }
        {
            String AstrBicg = "5.2010   -1.3320   -2.9380    3.0750  -13.3200;" +
                    "-0.2000   -7.1450   -8.4790  -12.5710  -23.2990;" +
                    "-0.3480   13.5140  -11.2010   -8.6550  -14.4910;" +
                    "-7.9820   -2.2480   25.2600   -1.7650    3.3350;" +
                    "10.1870   -5.8900   16.5550    7.9140    3.9140;";

            String bstrBicg = "4.4350;7.5150;9.0940;3.7330;1.1630";

            MatDouble A = Matrix.createMatrixDoubleFromString(AstrBicg);
            MatDouble b = Matrix.createMatrixDoubleFromString(bstrBicg);
            Krylov.BiCG.BiCG(A, b);

        }

        { // MGS Double

            String ss = "0.0840    0.0632   -0.0431    0.0118   -0.0790   -0.0512;" +
                    "0.1616    0.1913   -0.0961    0.0034   -0.1815   -0.1271;" +
                    "0.0234    0.0468   -0.0172   -0.0070   -0.0348   -0.0243;" +
                    "-0.4427   -0.3449    0.2297   -0.0548    0.4214    0.2716;" +
                    "-0.2444   -0.1769    0.1243   -0.0330    0.2269    0.1437;" +
                    "-0.1376   -0.0920    0.0687   -0.0229    0.1243    0.0795;";

            /* 5.2. 7 Classical Gram-Schmidt Algorithm */

            MatDouble A = Matrix.createMatrixDoubleFromString(ss);
            MatDouble Ariginal = Matrix.createMatrixDoubleFromString(ss);
            A.print();
            MatDouble ResQR = Matrix.createMatrixDoubleFromString("0.4435;0.7515;0.9094;0.3733;0.1163;");
            MGS.MGS_ResultDouble resD = MGS.MGS(A);
            MatDouble Q = resD.Q;
            MatDouble R = resD.R;
            R.print();
            ;
            // Q.print("Q=");
            MatDouble Qt = Q.t();
            // Qt.print("Q.t()=");
            // MatDouble eyemat = Matrix.AxB(Q, Qt);
            // eyemat.print();
            MatDouble Aprdoc = Matrix.AxB(R, Q);
            Aprdoc.t().print("prod A-Q*R = 0");

            Ariginal.sub(Aprdoc.t());
            Ariginal.print();

            // TEST_TEST_TEST_TEST ----
            // norm(A - resD.Q *resD.R)==EPS
            // resD.Q.t() * resD.Q = eye(n,n)

        }

        // Mat v=new Mat(new double[]{1,2},1,2);
        // Mat A=new Mat(new double[]{3,4,5,6},2,2);
        // FOM 1 part :

        // arnold mgs
        {
            String ss = "0.5201   -0.1332   -0.2938    0.3075   -1.3320;" +
                    "-0.0200   -0.7145   -0.8479   -1.2571   -2.3299;" +
                    "-0.0348    1.3514   -1.1201   -0.8655   -1.4491;" +
                    "-0.7982   -0.2248    2.5260   -0.1765    0.3335;" +
                    "1.0187   -0.5890    1.6555    0.7914    0.3914";

            Mat A = Matrix.createMatrixFromString(ss);
            clearConsole();

            Mat r0 = Matrix.createMatrixFromString("0.4435;0.7515;0.9094;0.3733;0.1163;");
            MatDouble rd0 = Matrix.createMatrixDoubleFromString("0.4435;0.7515;0.9094;0.3733;0.1163;");

            A.mult(10.f);
            A.print();
            r0.mult(10.f);
            // r0.print();
            // Matrix.Arnolid_MGS.Arnoldi_MGS(A, r0);

        }
        {
            MatBase<Double> matd = new MatBase<Double>(10, 10);
            matd = matd.zeros();
            matd.get(0, 0);

            MatBase<Double> matd2 = new MatBase<Double>(0.0, 10, 10);

            MatDouble matd3 = new MatDouble(0.0, 10, 10);
            matd3.set(0, 0, 1e-15 * 1.11);

        }
        {

            String adasd = "5.2010   -1.3320   -2.9380    3.0750  -13.3200;" +
                    "-0.2000   -7.1450   -8.4790  -12.5710  -23.2990;" +
                    "-0.3480   13.5140  -11.2010   -8.6550  -14.4910;" +
                    "-7.9820   -2.2480   25.2600   -1.7650    3.3350;" +
                    "10.1870   -5.8900   16.5550    7.9140    3.9140;";

            String bsrin = "4.4350;7.5150;9.0940;3.7330;1.1630";

            MatDouble H = Matrix.createMatrixDoubleFromString(adasd);
            MatDouble b = Matrix.createMatrixDoubleFromString(bsrin);
            b.print(15);
            Iterative.Krylov.FOM(H, b);

        }

        // FOM 2.parte : Hessenberg Upper linear
        {

            {

                String Hs = "-7.0073  -25.5034   -7.2471   -6.2820   -9.3134   18.5745   17.6621   -7.5956   12.3363    3.3774;"
                        +
                        "24.1596   16.5786  -11.7105   11.0157    7.5247   -0.4725  -27.3847   18.3076    1.3303   -9.3036;"
                        +
                        "0    6.9935  -12.7667    3.9863  -12.9426   -4.3088   -1.8099   10.7832   14.8306    6.1021;" +
                        "0         0   13.0521   -8.6599  -11.2597   -2.8007   -1.3682  -13.4021   -0.5319   13.5098;" +
                        "0         0         0    5.7274    0.8593    0.9828    0.3941    4.9465   -2.7429    0.6552;" +
                        "0         0         0         0    0.0000    0.0000   -0.0000   -0.0000   -0.0000   -0.0000;" +
                        "0         0         0         0         0    0.0000   -0.0000   -0.0000    0.0000    0.0000;" +
                        "0         0         0         0         0         0    0.0000    0.0000    0.0000    0.0000;" +
                        "0         0         0         0         0         0         0    0.0000   -0.0000   -0.0000;" +
                        "0         0         0         0         0         0         0         0    0.0000    0.0000;" +
                        "0         0         0         0         0         0         0         0         0    0.0000;";

                Mat Hmat = Matrix.createMatrixFromString(Hs);
                Double d = 1e-15;
                Double ddd = 1.0e-14 * 0.1332;

                System.out.println(d * 2.d);

                // Iterative.Krylov.FOM(Hmat,b);

                // Iterative.Krylov.UpperHessenbergLinearystem.GaussElimination(Hmat);

            }
            {

                String adasd = "5.2010   -1.3320   -2.9380    3.0750  -13.3200;" +
                        "-0.2000   -7.1450   -8.4790  -12.5710  -23.2990;" +
                        "-0.3480   13.5140  -11.2010   -8.6550  -14.4910;" +
                        "-7.9820   -2.2480   25.2600   -1.7650    3.3350;" +
                        "10.1870   -5.8900   16.5550    7.9140    3.9140;";

                String bsrin = "4.4350;7.5150;9.0940;3.7330;1.1630";

                Mat H = Matrix.createMatrixFromString(adasd);
                Mat b = Matrix.createMatrixFromString(bsrin);
                Iterative.Krylov.FOM(H, b);

            }

            // Iterative.Krylov.UpperHessenbergLinearystem.UpperHessenbergLinearystem(H,
            // r0);
            // 1.Iterative.Krylov.UpperHessenbergLinearystem.GaussElimination();;
            // 2.Iterative.Krylov.UpperHessenbergLinearystem.backwardSubs();

        }

        // Iterative.CS.class falta hacer el SOR de verdad!:-D
        {
            Mat A = Matrix.createMatrixFromString(".5 .125; .125 .25");
            Mat b = Matrix.createMatrixFromString("1 ;1");
            Iterative.SOR.SORResult sorres = Iterative.SOR.SORSolve(A, b, 1.f);

        }

        {
            Mat A = new Mat(new double[] {
                    2, 2, 2, 2, 2,
                    2, 2, 0, 0, 0,
                    2, 0, 1, 0, 0,
                    2, 0, 0, 1, 0,
                    2, 0, 0, 0, 1,
            }, 5, 5);

            Mat x = new Mat(new double[] { 1, 2, 3, 4, 5 }, 5, 1);
            Mat b = new Mat(new double[] {
                    0.4435,
                    0.7515,
                    0.9094,
                    0.3733,
                    0.1163,

            }, 5, 1);
            Iterative.CGIter.CGResult cGResult = Iterative.CGIter.CSStandard(A, b);
            int iii = cGResult.nIters;
            Mat bres = Axmult(A, cGResult.x);
            bres.print();
        }

        {
            // file and tring formate

            String ss = "0.5201   -0.1332   -0.2938    0.3075   -1.3320;" +
                    "-0.0200   -0.7145   -0.8479   -1.2571   -2.3299;" +
                    "-0.0348    1.3514   -1.1201   -0.8655   -1.4491;" +
                    "-0.7982   -0.2248    2.5260   -0.1765    0.3335;" +
                    "1.0187   -0.5890    1.6555    0.7914    0.3914";

            Mat newMatF = Matrix.createMatrixFromString(ss);
            newMatF.print();
        }

        // esto esta al reves mirar las hojas...
        // despues hacer house holder
        Mat v = new Mat(new double[] { 1, 2, 3, 4, 5, 6 }, 1, 6);
        Mat vp = new Mat(new double[] { 1, 2, 3, 4, 5, 6 }, 6, 1);
        Mat Atess = Mat.ones(32, 32);
        // Matrix.diag(Atess).print();

        // Mat.outerProduct(v,vp);
        // HouseholderVector(vp);

        {
            Mat AbyA = new Mat(new double[] { 0.7694, -0.0933, -1.1880, 0.5017, 1.3782,
                    -0.0933, 2.8459, -0.0846, -0.7585, 0.4862,
                    -1.1880, -0.0846, -0.5055, 0.2271, 0.0253,
                    0.5017, -0.7585, 0.2271, 0.4041, 0.5273,
                    1.3782, 0.4862, 0.0253, 0.5273, 2.7909 }, 5, 5);

            AbyA.print();

            // https://github.com/eeewxj/MATLAB/blob/master/%E6%95%B0%E5%80%BC%E5%88%86%E6%9E%90/jacobi_svd.m

            double pnorm1 = Matrix.norm(AbyA, Matrix.NORM.l1);
            double pnorm2 = Matrix.norm(AbyA, Matrix.NORM.l2);
            double pnormInf = Matrix.norm(AbyA, Matrix.NORM.Infinity);
            double pnorm = Matrix.norm(AbyA, Matrix.NORM.Frobenius);
            // JacobiEigen.JacobiEigenResult jeigenResult = JacobiEigen.JacobiEigen(AbyA);
            // JacobiEigen.JacobiClassicSVDEigen(AbyA);

        }

        {
            Mat AbyA2 = new Mat(new double[] {
                    0.5201, -0.1332, -0.2938, 0.3075, -1.3320,
                    -0.0200, -0.7145, -0.8479, -1.2571, -2.3299,
                    -0.0348, 1.3514, -1.1201, -0.8655, -1.4491,
                    -0.7982, -0.2248, 2.5260, -0.1765, 0.3335,
                    1.0187, -0.5890, 1.6555, 0.7914, 0.3914,
            }, 5, 5);
            boolean bt = false;
            if (bt) {
                HouseholderQR(AbyA2);
            } else {
                QRExplicitShift.SchurDecomposition(AbyA2);
            }

        }

        Mat hM = new Mat(new double[] {
                0.423, 0.327, -1.322, 0.350,
                -1.670, 1.083, 0.925, 1.250,
                0.472, 1.006, 0.000, 0.930,
                -1.213, -0.651, -0.055, 0.240,
                0.066, 0.257, 0.911, -0.690,
                0.652, -0.944, 0.595, -0.652,
        }, 6, 4);

        // cholensky block
        {
            Mat cholAegBlock = new Mat(new double[] {
                    25, 15, -5, 1, 2, 1,
                    15, 18, 0, 1, 1, 1,
                    -5, 0, 11, 1, 1, 1,
                    1, 1, 1, 5, 1, 1,
                    1, 1, 1, 1, 5, 1,
                    1, 1, 1, 1, 1, 1
            }, 6, 6);

            CholeskyFactorization.CholeskyResult choleReSBLOCK = CholeskyFactorization
                    .CholeskyFactorization_BlockIterative(cholAegBlock, 2);
        }

        // cholensky

        {
            Mat cholAeg = new Mat(new double[] {
                    25, 15, -5, 1, 2,
                    15, 18, 0, 1, 1,
                    -5, 0, 11, 1, 1,
                    1, 1, 1, 5, 1,
                    1, 1, 1, 1, 5,
            }, 5, 5);

            CholeskyFactorization.CholeskyResult choleReS = CholeskyFactorization
                    .CholeskyFactorization_CholeskyBanachiewicz(cholAeg);

        }

        /*
         * Mat subm = hM.getSubMatr(0, 4,0, 6);
         * 
         * hM.print();
         * subm.print();
         * 
         * Mat.multVectorLeftByMatrix(v, subm);
         */

        {
            Mat L = new Mat(new double[] {
                    0.423, 0.327, -1.322, 0.350,
                    -1.670, 1.083, 0.925, 1.250,
                    0.472, 1.006, 0.000, 0.930,
                    -1.213, -0.651, -0.055, 0.240,
                    0.066, 0.257, 0.911, -0.690,
                    0.652, -0.944, 0.595, -0.652,
            }, 6, 4);
            L = Mat.eyes(6, 6);
            L.print();
            Mat b = new Mat(L.r, 1);
            b = b.zeros();

            //
        }
        {

            Mat ALu = new Mat(new double[] {
                    1, 1, 1, 1, 1, 1,
                    1, 2, 3, 4, 5, 6,
                    1, 3, 6, 10, 15, 21,
                    1, 4, 10, 20, 35, 56,
                    1, 5, 15, 35, 70, 126,
                    1, 6, 21, 56, 126, 252,
            }, 6, 6);

            // Matrix.LUFactoriation.LUResult LU =
            // Matrix.LUFactoriation.LUOuterProduct(ALu);
            // LU.L.print();
            // LU.U.print();
            // Mat b = new Mat(new double[]{
            // 6,
            // 21,
            // 56,
            // 126,
            // 252,
            // 462,
            // },LU.L.r, 1);

            // Mat X=Matrix.ForwardSubstituionRow(LU.L, b);

            // X = Matrix.BackSubstitutionRow(LU.U, X);

            // X.print();

        }

        // partial pivoting total pivoting
        // file:///C:/Users/cmfdez/Desktop/CODE/reacttypescript0/server2/javashit/PdftryMaven/cmf-pdf/src/main/java/cmf/colors/math420-UPS-spring-2014-reid-LU-pivoting.pdf
        {

            Mat ALu = new Mat(new double[] {
                    1, 1, 1, 1, 1, 1,
                    1, 2, 3, 4, 5, 6,
                    1, 3, 6, 10, 15, 21,
                    1, 4, 10, 20, 35, 56,
                    1, 5, 15, 35, 70, 126,
                    1, 6, 21, 56, 126, 252,
            }, 6, 6);
            int rowindexmax = ALu.maxElementColumn(1);
            Vector2i rowcolumMaxElement = ALu.maxElementSubMatrix(0, 0, ALu.r, ALu.c);
            // System.out.println(ALu.get(rowcolumMaxElement.x, rowcolumMaxElement.y));
            Vector2i orgDst = new Vector2i();
            orgDst.x = 0;
            orgDst.y = 5;
            Vector2i[] orgDsts = new Vector2i[1];
            orgDsts[0] = orgDst;

            ALu.print();
            Mat perAlu = ALu.permuteByRows(orgDsts);
            ALu.print();
            perAlu.print();
            System.out.println("");

        }

        // partial pivoting total pivoting
        // file:///C:/Users/cmfdez/Desktop/CODE/reacttypescript0/server2/javashit/PdftryMaven/cmf-pdf/src/main/java/cmf/colors/math420-UPS-spring-2014-reid-LU-pivoting.pdf
        {
            clearConsole();

            Mat ALu = new Mat(new double[] {
                    1, 1, 1, 1, 1, 1,
                    1, 2, 3, 4, 5, 6,
                    1, 3, 6, 10, 15, 21,
                    1, 4, 10, 20, 35, 56,
                    1, 5, 15, 35, 70, 126,
                    1, 6, 21, 56, 126, 252,
            }, 6, 6);
            int rowindexmax = ALu.maxElementColumn(1);
            Vector2i rowcolumMaxElement = ALu.maxElementSubMatrix(0, 0, ALu.r, ALu.c);
            // System.out.println(ALu.get(rowcolumMaxElement.x, rowcolumMaxElement.y));
            Vector2i orgDst = new Vector2i();
            orgDst.x = 0;
            orgDst.y = 5;

            // quiero conservar la Martrix alu esto parece que no va!
            Mat perAlu0 = ALu.permuteByRow(new Vector2i(0, 5));
            Mat perAlu1 = perAlu0.permuteByColumn(orgDst);

            // perAlu1.print();
            // System.out.println("");

        }

        // partial pivoting total pivoting
        // file:///C:/Users/cmfdez/Desktop/CODE/reacttypescript0/server2/javashit/PdftryMaven/cmf-pdf/src/main/java/cmf/colors/math420-UPS-spring-2014-reid-LU-pivoting.pdf
        {
            clearConsole();

            Mat ALu = new Mat(new double[] {
                    1, 1, 1, 1, 1, 1,
                    1, 2, 3, 4, 5, 6,
                    1, 3, 6, 10, 15, 21,
                    1, 4, 10, 20, 35, 56,
                    1, 5, 15, 35, 70, 126,
                    1, 6, 21, 56, 126, 252,
            }, 6, 6);
            LUFactoriation.LUResult LU = LUFactoriation.LUOuterProductPartialPivoting(ALu);

        }

        Mat Agivens = new Mat(new double[] {
                1, 2, 3,
                4, 5, 6,
                7, 8, 9,
        }, 3, 3);
        Agivens.print();
        Matrix.GivensQR(Agivens);

        m.getColumn(0).print();
        m.getColumn(1).print();
        double d = m.getRow(0).norm2();
        m.div(d);

        m.print();

        return;

    }

}
