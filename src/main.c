/*
 * ======================================================================================
 * File: main.c
 * Project: Numerical Analysis Solver
 * Author: Gürsel Uyanık
 * GitHub: https://github.com/1Gursel8
 *
 * Description:
 * This program implements 10 fundamental numerical analysis methods including 
 * Root Finding (Bisection, Regula-Falsi, Newton-Raphson), Linear Algebra 
 * (Matrix Inversion, Gauss Elimination, Gauss-Seidel), and Calculus algorithms.
 * * It features a custom equation parser that allows users to input mathematical 
 * functions directly via the console (CLI).
 * ======================================================================================
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

typedef struct{
    double katsayi;
    double degisken;
    double us;
}polinom;

typedef struct{
    double taban;
    double us;
    double katsayi;
}ustel;

typedef struct{
    double katsayi;
    double ic;
    double us;
}trigonometri;

typedef struct{
    double katsayi;
    double taban;
    double us;
    double ic;
}logaritma;

typedef struct{
    char ad;
    double deger;
}degisken; // Değişkenlerin ismini ve değerini tek bir yerde toplamak için oluşturulmuş bir struct

int faktoriyel(int sayi)
{
    int i, dongu, sonuc = 1;
    dongu = sayi;
    for (i = 0; i < dongu; i++)
    {
        sonuc = sonuc * sayi;
        sayi -= 1;
    }
    return sonuc;
}

double sonucpolinom(polinom a) // x^0 için gerekli bu fonksiyon
{
    double sonuc;
    if (a.us == 0)
    {
        return a.katsayi;
    }
    else
    {
        return pow(a.degisken,a.us)*a.katsayi;
    }
}

double polinomSonuc(double x ,char dizi[], int bas, int son)
{
    int i, j, fark;
    double sonuc;
    polinom poli;
    poli.degisken = x;
    poli.us = 1;
    poli.katsayi = 1;
    i = bas;
    while ((dizi[i] != '^') && (dizi[i] != 'x')) // ^ veya x'e kadar i değeri azaltma
    {
        i -= 1;
    }
    if (dizi[i] == '^') // ^ varsa üs vardır. 
    {
        poli.us = 0;
        fark = bas - i - 1;
        i = bas - 1;
        for (j = 0; j < fark; j++)
        {
            if (j != (fark-1))
            {
                poli.us += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                i -= 1;
            }
            else
            {
                if (dizi[i] == '-') // Negatif olup olmadığının kontrolü
                {
                    poli.us = poli.us * (-1);
                }
                else
                {
                    poli.us += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                    i -= 1;
                }
            }
        }
    }
    while (dizi[i] != 'x') // x'e kadar i'yi azaltma
    {
        i -= 1;
    }
    fark = (i-1) - son;
    if (fark > 0) // Fark 1'den büyükse katsayı veya - vardır. Katsayıyı 0 yaparak ekleme yapmak veya -1 yapmak gerekir.
    {
        if (fark == 1)
        {
            if (dizi[i-1] == '-') // x'in başında sadece - var mı diye bakma
            {
                poli.katsayi = -1;
            }
            else if (dizi[i-1] == 'e') // x'in başında sadece e var mı diye bakma
            {
                poli.katsayi = 2.7182;
            }
            else 
            {
                poli.katsayi = 0;
            }
        }
        else if (fark == 2)
        {
            if (dizi[i-1] == 'e')
            {
                poli.katsayi = -2.7182;
            }
            else
            {
                poli.katsayi = 0;
            }
        }
        else
        {
            poli.katsayi = 0;
        }
    }
    i -= 1;
    if ((dizi[i] != '-') && (dizi[i] != 'e')) // -x yoksa katsayı bakar
    {
        for (j = 0; j < fark; j++) // Katsayıyı 10'un katları ile ekleme
        {
            if (j != (fark-1))
            {
                poli.katsayi += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                i -= 1;
            }
            else
            {
                if (dizi[i] == '-') // Negatif olup olmadığının kontrolü
                {
                    poli.katsayi = poli.katsayi * (-1);
                }
                else
                {
                    poli.katsayi += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                    i -= 1;
                }
            }
        }
    }
    sonuc = sonucpolinom(poli); //sonucpolinom ile sonucu elde etme
    return sonuc;
}

double ustPolinomSonuc(double x, double deger, char dizi[], int bas, int son)
{
    int i, j, fark;
    double sonuc;
    polinom poli;
    poli.degisken = x;
    poli.us = deger;
    poli.katsayi = 1;
    i = bas;
    while (dizi[i] != 'x') // x'e kadar i'yi azaltma
    {
        i -= 1;
    }
    i -= 1;
    fark = i - son; // Katsayının kaç basamaklı olduğunu bakmak
    if (fark > 0) // Fark 1'den büyükse katsayı veya - vardır. Katsayıyı 0 yaparak ekleme yapmak veya -1 yapmak gerekir.
    {
        if (fark == 1)
        {
            if (dizi[i] == '-') // x'in başında sadece - var mı diye bakma
            {
                poli.katsayi = -1;
            }
            else if (dizi[i] == 'e') // x'in başında sadece e var mı diye bakma
            {
                poli.katsayi = 2.7182;
            }
            else 
            {
                poli.katsayi = 0;
            }
        }
        else if (fark == 2)
        {
            if (dizi[i] == 'e')
            {
                poli.katsayi = -2.7182;
            }
            else
            {
                poli.katsayi = 0;
            }
        }
        else
        {
            poli.katsayi = 0;
        }
    }
    if (dizi[i] != '-') // -x yoksa katsayı bakar
    {
        for (j = 0; j < fark; j++) // Katsayıyı 10'un katları ile ekleme
        {
            if (j != (fark-1))
            {
                poli.katsayi += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                i -= 1;
            }
            else
            {
                if (dizi[i] == '-') // Negatif olup olmadığının kontrolü
                {
                    poli.katsayi = poli.katsayi * (-1);
                }
                else
                {
                    poli.katsayi += (dizi[i] - '0')*pow(10,j); // Üsse 10'un katları ile çarparak ekleme
                    i -= 1;
                }
            }
        }
    }
    sonuc = sonucpolinom(poli); // sonucpolinom ile sonucu elde etme
    return sonuc;
}

double ustelSonuc (double x, double deger, char dizi[], int bas, int son)
{
    int i, j, fark, usnokta;
    double sonuc;
    ustel ust;
    ust.us = deger;
    ust.taban = 0;
    ust.katsayi = 1;
    i = bas;
    usnokta = i - 1;
    while ((dizi[i] != '*') && (i > son)) // Katsayı noktasına kadar i'yi azaltma
    {
        i -= 1;
    }
    if (i == son) // Katsayı yoktur.
    {
        fark = (usnokta-1) - son; // Tabanın kaç basamaaklı olduğuna bakma
        usnokta -= 1;
        if (fark == 1)
        {
            if (dizi[usnokta] == 'e') // e^ ifade var mı diye kontrol
            {
                ust.taban = 2.7182;
            }
            else
            {
                for (j = 0; j < fark; j++) // Tabana 10'un katlarına göre değer ekleme
                {
                    ust.taban += (dizi[usnokta]-'0')*pow(10,j);
                    usnokta -= 1;
                }
            }
        }
        else
        {
            for (j = 0; j < fark; j++) // Tabana 10'un katlarına göre değer ekleme
            {
                ust.taban += (dizi[usnokta]-'0')*pow(10,j);
                usnokta -= 1;
            }
        }
    }
    else
    {
        fark = (usnokta-1) - i; // Tabanın kaç basamaaklı olduğuna bakma
        usnokta -= 1;
        if (fark == 1)
        {
            if (dizi[usnokta] == 'e') // e^ ifade var mı diye kontrol
            {
                ust.taban = 2.7182;
            }
            else
            {
                for (j = 0; j < fark; j++) // Tabana 10'un katlarına göre değer ekleme
                {
                    ust.taban += (dizi[usnokta]-'0')*pow(10,j);
                    usnokta -= 1;
                }
            }
        }
        else
        {
            for (j = 0; j < fark; j++) // Tabana 10'un katlarına göre değer ekleme
            {
                ust.taban += (dizi[usnokta]-'0')*pow(10,j);
                usnokta -= 1;
            }
        }
        if (dizi[i-1] == 'x')
        {
            if (dizi[i-2] == '-') // -x var mı kontrolü
            {
                ust.katsayi = x * (-1);
            }
            else
            {
                ust.katsayi = x;
            }
        }
        else
        {
            ust.katsayi = 0;
            fark = (i-1) - son;
            i -= 1;
            for (j = 0; j < fark; j++)
            {
                if (j != (fark-1))
                {
                    ust.katsayi += (dizi[i]-'0')*pow(10,j);
                    i -= 1;
                }
                else
                {
                    if (dizi[i] == '-') // Son eleman - mi kontrolü
                    {
                        ust.katsayi = ust.katsayi * (-1);
                        i -= 1;
                    }
                    else
                    {
                        ust.katsayi += (dizi[i]-'0')*pow(10,j);
                        i -= 1;
                    }
                }
            }
        }
    }
    sonuc = (pow(ust.taban,ust.us))*ust.katsayi; // Elde ettiğimiz değerlerle sonucu bulma
    return sonuc;
}

double logSonuc (double x, double deger, char dizi[], int bas, int son)
{
    int i, j, k, fark;
    double sonuc;
    logaritma logarit;
    logarit.ic = deger;
    logarit.us = 1;
    logarit.katsayi = 1;
    i = bas;
    while ((dizi[i] != '^') && (dizi[i] != 'l')) // Üs var mı diye bakmak için i'yi azaltma
    {
        i -= 1;
    }
    if (dizi[i] == '^') // ^ varsa üs vardır.
    {
        logarit.us = 0; // Ekleme işlemi için us değerini 0 yapma
        j = bas;
        while (dizi[j] != '_') // Log tabanına kadar gelme için i'yi azaltma
        {
            j -= 1;
        }
        fark = (j-1)-i; // Üssün değerinin basamak sayısı
        j -= 1;
        if (fark == 1) // Sadece e var mı diye bakma
        {
            if (dizi[j] == 'e')
            {
                logarit.us = 2.7182;
            }
            else
            {
                for (k = 0; k < fark; k++)
                {
                    logarit.us += (dizi[j]-'0')*pow(10,k);
                    j -= 1;
                }
            }
        }
        else if (fark == 2) // -e var mı diye bakma
        {
            if (dizi[j] == 'e')
            {
                logarit.us = -2.7182;
            }
            else
            {
                for (k = 0; k < 1; k++)
                {
                    logarit.us += (dizi[j]-'0')*pow(10,k);
                    logarit.us = logarit.us * (-1);
                    j -= 1;
                }
            }
        }
        else
        {
            for (k = 0; k < fark; k++)
            {
                if (k != (fark-1))
                {
                    logarit.us += (dizi[j]-'0')*pow(10,k);
                    j -= 1;
                }
                else
                {
                    if (dizi[j] == '-') // Negatif değer var mı bakma
                    {
                        logarit.us = logarit.us * (-1);
                        j -= 1;
                    }
                    else
                    {
                        logarit.us += (dizi[j]-'0')*pow(10,k);
                        j -= 1;
                    }
                }
                
            }
        }
    }
    i = bas;
    while (dizi[i] != 'l') // log yazısının 'l' noktasına kadar gelme
    {
        i -= 1;
    }
    fark = (i-1) - son; // l ile son arasında log'un katsayısı yer alır
    i -= 1;
    if (fark > 0) // fark 0'dan farklı ise demek ki katsayı vardır.
    {
        if (fark == 1) // e var mı
        {
            if (dizi[i] == 'e')
            {
                logarit.katsayi = 2.7182;
            }
            else
            {
                logarit.katsayi = 0; // Katsayıya ekleme işlemi için katsayi 0 yapılır
            }
        }
        else if (fark == 2) // -e var mı
        {
            if (dizi[i] == 'e')
            {
                logarit.katsayi = -2.7182;
            }
            else
            {
                logarit.katsayi = 0; // Katsayıya ekleme işlemi için katsayi 0 yapılır
            }
        }
        else
        {
            logarit.katsayi = 0;
        }
    }
    if (dizi[i] != 'e')
    {
        for (j = 0; j < fark; j++) // Katsayıya 10'un katlarına göre değer ekleme
        {
            if (j != (fark-1))
            {
                logarit.katsayi += (dizi[i]-'0')*pow(10, j);
                i -= 1;
            }
            else
            {
                if (dizi[i] == '-')
                {
                    logarit.katsayi = logarit.katsayi * (-1);
                    i -= 1;
                }
                else
                {
                    logarit.katsayi += (dizi[i]-'0')*pow(10, j);
                    i -= 1;
                }
            }
        }
    }
    i = bas - 1; // Taban değerin sonu
    if (dizi[i] == 'e') // Taban e mi kontrolü
    {
        sonuc = pow(log(logarit.ic),logarit.us)*logarit.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == '0') && (dizi[i-1] == '1')) // Taban 10 mu kontrolü
    {
        sonuc = pow(log10(logarit.ic),logarit.us)*logarit.katsayi;
        return sonuc;
    }
    else if (dizi[i] == 'x') // Taban değeri x mi kontrolü
    {
        logarit.taban = x;
        sonuc = pow((log(logarit.ic)/log(logarit.taban)),logarit.us)*logarit.katsayi;
        return sonuc;
    }
    else // Başka bir sayı mı
    {
        logarit.taban = 0; // Toplama için değeri 0 yapma
        while (dizi[i] != '_') // Taban değerine kadar gel
        {
            i -= 1;
        }
        fark = bas - 1 - i; // Tabanın kaç basamaklı sayıdan oluştuğuna bakma
        i = bas - 1;
        for (j = 0; j < fark; j++) // Tabana 10'un katlarına ekleme
        {
            logarit.taban += (dizi[i]-'0')*pow(10,j);
            i -= 1;
        }
        sonuc = pow((log(logarit.ic)/log(logarit.taban)),logarit.us)*logarit.katsayi;
        return sonuc;
    }
}

double trigonometriSonuc (double deger, char dizi[], int bas, int son)
{
    int i, j, fark;
    double sonuc;
    trigonometri trigo;
    trigo.ic = deger;
    trigo.us = 1;
    trigo.katsayi = 1;
    i = son + 1;
    while (((dizi[i]>'0') && (dizi[i]<'9')) || (dizi[i] == '-') || (dizi[i] == 'e')) // 0 ile 9 arasında değer olduğu sürece i artar.
    {
        i += 1;
    }
    i -= 1;
    fark = i - son; // Katsayının basamak sayısı
    if (fark > 0) // Fark sıfırdan farklı ise katsayı var demektir.
    {
        if (fark == 1)
        {
            if (dizi[son+1] == 'e') // e var mı
            {
                trigo.katsayi = 2.7182;
            }
            else if (dizi[son+1] == '-') // - var mı
            {
                trigo.katsayi = -1;
            }
            else
            {
                trigo.katsayi = 0; // Toplama için katsayi 0 yapılır.
            }
        }
        else if (fark == 2) // -e var mı
        {
            if (dizi[son+2] == 'e')
            {
                trigo.katsayi = -2.7182;
            }
            else
            {
                trigo.katsayi = 0;
            }
        }
        else
        {
            trigo.katsayi = 0;
        }
    }
    if ((dizi[son+1] != 'e') && (dizi[son+2] != 'e')) // e yoksa toplama yap
    {
        for (j = 0; j < fark; j++)
        {
            if (j != (fark-1))
            {
                trigo.katsayi += (dizi[i]-'0')*pow(10,j);
                i -= 1;
            }
            else
            {
                if (dizi[i] == '-')
                {
                    trigo.katsayi = trigo.katsayi * (-1);
                    i -= 1;
                }
                else
                {
                    trigo.katsayi += (dizi[i]-'0')*pow(10,j);
                    i -= 1;
                }
            }
        }
    }
    i = bas; // Baştan başlama
    while((dizi[i] != '^')&&((dizi[i]<'0') || (dizi[i]>'9'))) // Üs var mı kontrolü
    {
        i -= 1;
    }
    if (dizi[i] == '^') // ^ varsa üs vardır.
    {
        trigo.us = 0; // Toplama için sıfırlama
        fark = bas - 1 - i; // Üssün basamak sayısını öğrenme
        if (fark > 0)
        {
            if (fark == 1)
            {
                if (dizi[bas-1] == 'e') // e var mı
                {
                    trigo.us = 2.7182;
                }
                else
                {
                    trigo.us = 0;
                }
            }
            else if (fark == 2) // -e var mı
            {
                if (dizi[bas-1] == 'e')
                {
                    trigo.us = -2.7182;
                }
                else
                {
                    trigo.us = 0;
                }
            }
            else
            {
                trigo.us = 0;
            }
        }
        i = bas - 1;
        if (dizi[bas-1] != 'e')
        {
            for (j = 0; j < fark; j++) // Üsse 10'un katlarına göre ekleme
            {
                if (j != (fark-1))
                {
                    trigo.us += (dizi[i]-'0')*pow(10,j);
                    i -= 1;
                }
                else
                {
                    if (dizi[i] == '-') // Sonda - var mı
                    {
                        trigo.us = trigo.us * (-1);
                        i -= 1;
                    }
                    else
                    {
                        trigo.us += (dizi[i]-'0')*pow(10,j);
                        i -= 1;
                    }
                }
            }
        }
    }
    i = bas; // Baştan başlama
    while((dizi[i] != '^') && ((dizi[i]>'z') || (dizi[i]<'a'))) // Üsse veya trigonometrik yazıya kadar i azaltma, harflere gelince veya ^ işaretine gelince duracak.
    {
        i -= 1;
    }
    if (dizi[i] == '^') // Üs'e denk gelindiyse i'yi 1 azaltma
    {
        i -= 1;
    }
    if ((dizi[i] == 'n')&&(dizi[i-1]== 'i') && (dizi[i-3] != 'c')) // sin kontrolü
    {
        sonuc = pow(sin(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 's')&&(dizi[i-1]== 'o') && (dizi[i-3] != 'c')) // cos kontrolü
    {
        sonuc = pow(cos(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'n')&&(dizi[i-1]== 'a') && (dizi[i-3] != 'c')) // tan kontrolü
    {
        sonuc = pow(tan(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 't')&&(dizi[i-1]== 'o') && (dizi[i-3] != 'c')) // cot kontrolü
    {
        sonuc = pow((cos(trigo.ic)/sin(trigo.ic)),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'n')&&(dizi[i-1]== 'i') && (dizi[i-3] == 'c')) // arcsin kontrolü
    {
        sonuc = pow(asin(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 's')&&(dizi[i-1]== 'o') && (dizi[i-3] == 'c')) // arccos kontrolü
    {
        sonuc = pow(acos(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'n')&&(dizi[i-1]== 'a') && (dizi[i-3] == 'c')) // arctan kontrolü
    {
        sonuc = pow (atan(trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 't')&&(dizi[i-1]== 'o') && (dizi[i-3] == 'c')) // arccot kontrolü
    {
        sonuc = pow(atan(1/trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'c')&&(dizi[i-1]== 'e') && (dizi[i-3] != 'c')) // sec kontrolü
    {
        sonuc = pow((1/cos(trigo.ic)),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'c')&&(dizi[i-1]== 's') && (dizi[i-3] != 'c')) // csc kontrolü
    {
        sonuc = pow((1/sin(trigo.ic)),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'c')&&(dizi[i-1]== 'e') && (dizi[i-3] == 'c')) // arcsec kontrolü
    {
        sonuc = pow(acos(1/trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else if ((dizi[i] == 'c')&&(dizi[i-1]== 's') && (dizi[i-3] == 'c')) // arccsc kontrolü
    {
        sonuc = pow(asin(1/trigo.ic),trigo.us)*trigo.katsayi;
        return sonuc;
    }
    else // Hiçbiri yoksa 0 döndürür, hatalı sonuç
    {
        return 0;
    }
}

double denklemSonuc(char dizi[], double x)
{
    double islemsonuc, denklemsonuc = 0.0;
    int i = 0, j, parantezsayisi = 0, parantezbas, parantezson, flag2;
    while (dizi[i] != '\0') // Dizinin eleman sayısını bulma
    {
        i += 1;
    }
    while(i != 0) // Sondan başa kadar işlemleri tek tek incelemek için while
    {
        islemsonuc = 0; // Her döngü sonunda 0 yaparak işlemleri ayrı ayrı toplamak
        parantezsayisi = 0; // Her döngü sonunda 0 yaparak parantez döngüsünün sonsuza girmesi engellenir.
        while (dizi[i] != '(') // İlk başlangıç parantezine kadar i'yi azaltma
        {
            if (dizi[i] == ')') // Kapatma parantezi sayısı toplam parantez sayısına eşittir.
            {
                parantezsayisi += 1; // Parantez sayısı tutma
                parantezbas = i; // En son kapatma parantezi en içteki parantezdir.
            }
            i -= 1;
        }
        parantezson = i; // En içteki parantezin başlangıcını kaydetme
        for (j = 0; j < parantezsayisi; j++)
        {
            if (j == 0) // En içteki parantezdir, kesin polinomdur.
            {
                islemsonuc = polinomSonuc(x, dizi, parantezbas, parantezson);
                if (parantezsayisi != 1) // Tek parantez yoksa parantezson ve parantezbas güncellemesi yapılmalıdır.
                {
                    parantezbas = parantezson; // Yeni Başlangıç noktası eski bitiş noktasıdır.
                    i = parantezson - 1;
                    while (dizi[i] != '(') // Yeni '('a kadar i azaltma
                    {
                        i -= 1;
                    }
                    parantezson = i; // Yeni bitiş noktasını kaydetme
                }
            }
            else // Birden fazlaki parantez varsa ilkinden sonraki parantezlerde her şey olabilir.
            {
                flag2 = 0;
                i = parantezbas-1;
                while (((dizi[i] != 'x') || (dizi[i+1] != '^')) && (i > parantezson)) // x^ bir ifade var mı diye kontrol
                {
                    i -= 1;
                }
                if (i != parantezson) // i sayısı parantezson'un dışına çıktı mı, çıkmadıysa x^ ifade vardır.
                {
                    islemsonuc = ustPolinomSonuc(x, islemsonuc, dizi, parantezbas, parantezson);
                    flag2 = 1;
                }
                i = parantezbas - 1;
                while ((((dizi[i]<'0')||(dizi[i]>'9')) || (dizi[i+1] != '^')) && (i > parantezson) && (flag2 == 0)) // sayi^ bir ifade var mı diye kontrol
                {
                    i -= 1;
                }
                if ((flag2 == 0) && (i != parantezson)) // i sayısı parantezson'un dışına çıkmamış ve flag2=0 ise üstel fonksiyon vardır.
                {
                    islemsonuc = ustelSonuc(x, islemsonuc, dizi, parantezbas, parantezson);
                    flag2 = 1;
                }
                i = parantezbas - 1;
                while (((dizi[i] != 'e') || (dizi[i+1] != '^')) && (i > parantezson) && (flag2 == 0)) // e^ bir ifade var mı diye kontrol
                {
                    i -= 1;
                }
                if ((flag2 == 0) && (i != parantezson)) // i sayısı parantezson'un dışına çıkmamış ve flag2=0 ise üstel fonksiyon vardır.
                {
                    islemsonuc = ustelSonuc(x, islemsonuc, dizi, parantezbas, parantezson);
                    flag2 = 1;
                }
                i = parantezbas - 1;
                while ((dizi[i] != 'l') && (i > parantezson) && (flag2 == 0)) // log ifade var mı diye kontrol
                {
                    i -= 1;
                }
                if ((flag2 == 0) && (i != parantezson)) // flag2=0 ve i parantezson'un dışına çıkmadıysa log ifade var demektir.
                {
                    islemsonuc = logSonuc(x, islemsonuc, dizi, parantezbas, parantezson);
                    flag2 = 1;
                }
                if (flag2 == 0) // Şu ana kadar flag2 = 0 olmadıysa trigonometrik bir fonksiyon var demektir.
                {
                    islemsonuc = trigonometriSonuc(islemsonuc, dizi, parantezbas, parantezson);
                }
                if (j != (parantezsayisi-1)) // Son parantezde olup olmadığımızın kontrolü
                {
                    parantezbas = parantezson; // Yeni başlangıç ve bitiş değerlerini kaydetme
                    i = parantezson - 1;
                    while (dizi[i] != '(')
                    {
                        i -= 1;
                    }
                    parantezson = i;
                }
            }
        }
        i = parantezson;
        if (i == 0) // Denklemin sonuna gelmişizdir, i = 0 yaparak while döngüsünden çıkılır.
        {
            denklemsonuc += islemsonuc; 
        }
        else if (dizi[parantezson-1] == '+')
        {
            denklemsonuc += islemsonuc;
            i -= 1; // Başlangıç parantezinde takılmaması için 1 önceki değere gideriz.
        }
        else
        {
            denklemsonuc -= islemsonuc;
            i -= 1; // Başlangıç parantezinde takılmaması için 1 önceki değere gideriz.
        }
    }
    return denklemsonuc;
}

double ileriTurev(double x0, double h, char dizi[])
{
    double x1, y0, y1, turev;
    x1 = x0 + h;
    y0 = denklemSonuc(dizi, x0);
    y1 = denklemSonuc(dizi, x1);
    turev = (y1 - y0)/h;
    return turev;
}

double geriTurev(double x0, double h, char dizi[])
{
    double x1, y0, y1, turev;
    x1 = x0 - h;
    y0 = denklemSonuc(dizi, x0);
    y1 = denklemSonuc(dizi, x1);
    turev = (y0 - y1)/h;
    return turev;
}

double merkeziTurev(double x0, double h, char dizi[])
{
    double x1, y1, x2, y2, turev;
    x1 = x0 - h;
    x2 = x0 + h;
    y2 = denklemSonuc(dizi, x2);
    y1 = denklemSonuc(dizi, x1);
    turev = (y2 - y1)/(2*h);
    return turev;
}

void bisection()
{
    int flag = 0, flag2 = 0, i; // Değişkenleri tanımlama
    double a, b, pozitif, negatif, yenideger, yenidegersonuc, ya, yb, epsilon, hata;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Matris oluşturma
    printf("\nDenklemi giriniz: \n"); // Denklem bilgisini alma
    scanf("%s", denklem);
    while (flag == 0) // a ve b değerlerini alma ve [a,b] aralığında kök olup olmadığına bakma
    {
        printf("\nBaşlangıç x değerlerini giriniz\n");
        printf("\na = ");
        scanf("%lf",&a);
        printf("\nb = ");
        scanf("%lf", &b);
        ya = denklemSonuc(denklem, a);
        yb = denklemSonuc(denklem, b);
        printf("\nEpsilon değerini giriniz: \n"); // Epsilon değerini kullanıcıdan alma
        scanf("%lf", &epsilon);
        if ((ya*yb) < 0) // Sonuçların çarpımı negatifse kök var demektir.
        {
            flag = 1;
            if (ya < 0) // Denklem sonuçları pozitif ve negatif değerleri belirleme
            {
                negatif = a;
                pozitif = b;
            }
            else
            {
                negatif = b;
                pozitif = a;
            }
        }
        else if ((ya*yb) == 0)
        {
            if ((ya == 0) && (yb == 0))
            {
                printf("\n%lf ve %lf denklemin kökleridir.\n", a, b);
                flag = 1;
                flag2 = 1;
            }
            else if (ya == 0)
            {
                printf("\n%lf denklemin köküdür.\n", a);
                flag = 1;
                flag2 = 1;
            }
            else if (yb == 0)
            {
                printf("\n%lf denklemin köküdür.\n", b);
                flag = 1;
                flag2 = 1;
            }
        }
        else
        {
            printf("\nGirdiğiniz aralıkta kök bulunmamaktadır. Lütfen başka değerler giriniz. \n");
        }
    }
    i = 1;
    hata = (fabs(pozitif - negatif))/(pow(2,i)); // Hata oranını bulma
    while ((hata > epsilon) && (flag2 == 0)) // Daha önce denklemin kökünün bulunmadığını ve hatanın epsilondan küçük olup olmadığının kontrolü
    {
        i += 1; // 2^i ifadesini her döngüde arttırmak için kullanılır.
        yenideger = (pozitif+negatif)/2; // Yeni x değerini elde etme
        yenidegersonuc = denklemSonuc(denklem,yenideger); // Yeni x değerinin sonucunu elde etme
        if (yenidegersonuc < 0)  // Sonucun negatif, pozitif veya 0'a eşit olması gibi durumların kontrolü
        {
            negatif = yenideger;
        }
        else if (yenidegersonuc > 0)
        {
            pozitif = yenideger;
        }
        else
        {
            flag2 = 1; // Kök bulunmuştur, hataya bakmaya gerek kalmaz.
            printf("\nDenklemin kökü %lf değeridir. \n", yenideger);
        }
        if (flag2 == 0)
        {
            hata = (fabs(pozitif - negatif))/(pow(2,i));
            printf("%d. iterasyon: f(%lf) = %lf\tHata: %lf\n", (i-1), yenideger, yenidegersonuc, hata);
            if (hata <= epsilon) // epsilondan küçük eşit hatamız varsa yeni elde ettiğimiz değeri yazdırmak için kontrol
            {
                yenideger = (pozitif+negatif)/2;
                printf("\nDenklemin kökü yaklaşık %lf değeridir.\n\n", yenideger);
            }
        }
    }
    free(denklem);
}

void regulaFalsi()
{
    int flag = 0, flag2 = 0, i; // Değişkenleri tanımlama
    double a, b, pozitif, negatif, yenideger, yenidegersonuc, ya, yb, ypozitif, ynegatif, epsilon, hata;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Matris oluşturma
    printf("\nDenklemi giriniz: \n"); // Denklem bilgisini alma
    scanf("%s", denklem);
    while (flag == 0) // a ve b değerlerini alma ve [a,b] aralığında kök olup olmadığına bakma
    {
        printf("\nBaşlangıç x değerlerini giriniz\n");
        printf("\na = ");
        scanf("%lf",&a);
        printf("\nb = ");
        scanf("%lf", &b);
        ya = denklemSonuc(denklem, a);
        yb = denklemSonuc(denklem, b);
        printf("\nEpsilon değerini giriniz: \n"); // Epsilon değerini kullanıcıdan alma
        scanf("%lf", &epsilon);
        if ((ya*yb) < 0) // Sonuçların çarpımı negatifse kök var demektir.
        {
            flag = 1;
            if (ya < 0) // Denklem sonuçları pozitif ve negatif değerleri belirleme
            {
                negatif = a;
                pozitif = b;
                ynegatif = ya;
                ypozitif = yb;
            }
            else
            {
                negatif = b;
                pozitif = a;
                ynegatif = yb;
                ypozitif = ya;
            }
        }
        else if ((ya*yb) == 0)
        {
            if ((ya == 0) && (yb == 0))
            {
                printf("\n%lf ve %lf denklemin kökleridir.\n", a, b);
                flag = 1;
                flag2 = 1;
            }
            else if (ya == 0)
            {
                printf("\n%lf denklemin köküdür.\n", a);
                flag = 1;
                flag2 = 1;
            }
            else if (yb == 0)
            {
                printf("\n%lf denklemin köküdür.\n", b);
                flag = 1;
                flag2 = 1;
            }
        }
        else
        {
            printf("\nGirdiğiniz aralıkta kök bulunmamaktadır. Lütfen başka değerler giriniz. \n");
        }
    }
    i = 1;
    hata = (fabs(pozitif - negatif))/(pow(2,i)); // Hata oranını bulma
    while ((hata > epsilon) && (flag2 == 0)) // Daha önce denklemin kökünün bulunmadığını ve hatanın epsilondan küçük olup olmadığının kontrolü
    {
        i += 1; // 2^i ifadesini her döngüde arttırmak için kullanılır.
        yenideger = ((pozitif*ynegatif)-(negatif*ypozitif))/(ynegatif-ypozitif); // Yeni x değerini elde etme
        yenidegersonuc = denklemSonuc(denklem,yenideger); // Yeni x değerinin sonucunu elde etme
        if (yenidegersonuc < 0)  // Sonucun negatif, pozitif veya 0'a eşit olması gibi durumların kontrolü
        {
            negatif = yenideger;
        }
        else if (yenidegersonuc > 0)
        {
            pozitif = yenideger;
        }
        else
        {
            flag2 = 1; // Kök bulunmuştur, hataya bakmaya gerek kalmaz.
            printf("\nDenklemin kökü %lf değeridir. \n", yenideger);
        }
        if (flag2 == 0)
        {
            hata = (fabs(pozitif - negatif))/(pow(2,i));
            printf("%d. iterasyon: f(%lf) = %lf\tHata: %lf\n", (i-1), yenideger, yenidegersonuc, hata);
            if (hata <= epsilon) // epsilondan küçük eşit hatamız varsa yeni elde ettiğimiz değeri yazdırmak için kontrol
            {
                printf("\nDenklemin kökü yaklaşık %lf değeridir.\n\n", yenideger);
            }
        }
    }
    free(denklem);
}

void newtonRaphson()
{
    int i, flag = 0;
    double x, y, turev, yenix, epsilon, hata, hassaslik = 0.001; // Değişken tanımlama
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Denklem için matris tanımlama
    printf("\nKullanılacak denklemi giriniz: \n");
    scanf("%s", denklem);
    printf("\nBaşlangıç değeri giriniz: \n");
    scanf("%lf", &x);
    printf("\nEpsilon değeri giriniz: \n");
    scanf("%lf", &epsilon);
    i = 1;
    while (flag == 0)
    {
        y = denklemSonuc(denklem, x);
        turev = merkeziTurev(x, hassaslik, denklem);
        yenix = x - (y/turev);
        hata = fabs(yenix - x);
        x = yenix;
        printf("x%d değeri= %lf\tHata = %lf\n", i, x, hata);
        if (hata <= epsilon)
        {
            flag = 1;
            printf("Denklemin kökü yaklaşık %lf değeridir.", x);
        }
        i += 1;
    }
    free(denklem);
}

void matrisTersi()
{
    int N, i, j, k, sayac, flag = 0, flag2 = 0; // Değişken tanımlamaları
    double sayi, bolen, carpim, oran;
    double ** matris;
    printf("\nKare matrisin boyut bilgisini giriniz: \n"); // Matris boyut bilgisi
    scanf("%d", &N);
    matris = (double**)calloc(N, sizeof(double*)); // Matris oluşturma
    for (i = 0; i < N; i++)
    {
        matris[i] = (double*)calloc((2*N), sizeof(double));
    }
    for (i = 0; i < N; i++) // Kullanıcıdan matris değerlerini alma
    {
        for (j = 0; j < N; j++)
        {
            printf("\nMatrisin %d. satırının %d. sütunun değerini giriniz: \n", (i+1), (j+1));
            scanf("%lf", &sayi);
            matris[i][j] = sayi;
        }
    }
    for (i = 0; i < N; i++) // Kullanıcının girdiği matrisin yanına birim matris yerleştirme
    {
        for (j = N; j < (2*N); j++)
        {
            if ((j-i) == N) // Köşegen kontrolü
            {
                matris[i][j] = 1.0;
            }
            else
            {
                matris[i][j] = 0.0;
            }
        }
    }
    printf("\n[A|I] Matrisi: \n"); //[A|I] matrisi yazdırma
    for (i = 0; i < N; i++)
    {
        for (j = 0; j < (2*N); j++)
        {
            printf("|%lf| ", matris[i][j]);
            if (j == (N-1))
            {
                printf(" |  ");
            }
        }
        printf("\n");
    }
    printf("\n");
    i = 0;
    while ((i<N) && (flag == 0)) // Matrisin tersinin alınıp alınamadığının kontrolü
    {
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) //Matrisin sütunlarındaki değerleri toplama
        {
            sayac = sayac + matris[j][i];
            j++;
        }
        if (sayac == 0) // Sütundaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nMatriste tüm değerlerin 0 olduğu bir sütun bulunmaktadır. Matrisin tersi alınamaz.\n");
            flag = 1;
        }
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) // Matrisin satırlarındaki değerleri toplama
        {
            sayac = sayac + matris[i][j]; 
            j++;
        }
        if (sayac == 0) // Satırdaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nMatriste tüm değerlerin 0 olduğu bir satır bulunmaktadır. Matrisin tersi alınamaz.\n");
            flag = 1;
        }
        i++;
    }
    i = 0;
    while ((i<(N-1)) && (flag == 0)) // Aynı orana sahip satır veya sütun var mı kontrolü
    {
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = matris[0][i]/matris[0][j];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != matris[k][i]/matris[k][j])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip sütunlar bulunmaktadır. Matrisin tersi alınamaz.\n");
            }
            j += 1;
        }
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = matris[i][0]/matris[j][0];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != matris[i][k]/matris[j][k])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip satırlar bulunmaktadır. Matrisin tersi alınamaz.\n");
            }
            j += 1;
        }
        i += 1;
    }
    if (flag == 0) // Matrisin tersi alınabiliyorsa tersine alma işlemine başlama
    {
        for (i = 0; i < N; i++) // Matristeki köşegenlerin 0 olup olmadığının kontrolü
        {
            if (matris[i][i] == 0.0) // Matristeki köşegenlerin 0 olup olmadığının kontrolü
            {
                j = 0;
                while ((j<N) && (matris[i][i] == 0.0)) // Matriste 0 olan köşegenin olduğu sütundaki 0 olmayan satırı bulma
                {
                    if (matris[j][i] != 0.0) // Her satırdaki denk gelen değer kontrolü
                    {
                        for (k = 0; k < (2*N); k++)
                        {
                            matris[i][k] = matris[i][k] + matris[j][k]; // Bulunan satırı köşegeni 0 olan satıra ekleme
                        }
                    }
                    j++;
                }
            }
        }
        for (i = 0; i < N; i++) // Kullanıcının girmiş olduğu matrisi birim matris yapma işlemi
        {
            bolen = matris[i][i]; // matris[i][i] degeri bolunme sonucu 1 olacağı için köşegen sonrası 1'e bölünme durumu olmaması için değişkene atama işlemi yapıldı.
            for (j = 0; j < (2*N); j++)
            {
                matris[i][j] = matris[i][j] / bolen; // Matrisin satırını köşegen değerine bölme
            }
            for (k = 0; k < N; k++) // Diğer satırların elimizdeki köşegene göre sıfırlama, satır gezme
            {
                if (k != i) // Köşegenin olduğu satırı sıfırlamamak için kontrol
                {
                    carpim = matris[k][i]; // Çıkarma işleminde matris[k][i] 1 olunca çarpmada etkisiz eleman olmaması için carpim adlı degiskende tutuyoruz.
                    for (j = 0; j < (2*N); j++) // Sütun gezme
                    {
                        matris[k][j] -= (matris[i][j] * carpim);
                    }
                }
            }
        }
        printf("\n[I|A-1] Matrisi: \n"); //[I|A-1] matrisi yazdırma
        for (i = 0; i < N; i++)
        {
            for (j = 0; j < (2*N); j++)
            {
                printf("|%lf| ", matris[i][j]);
                if (j == (N-1))
                {
                    printf(" |  ");
                }
            }
            printf("\n");
        }
        printf ("\n[A-1] Matrisi: \n"); // [A-1] matrisi yazdırma
        for (i = 0; i < N; i++)
        {
            for (j = N; j < (2*N); j++)
            {
                printf("|%lf| ", matris[i][j]);
            }
            printf("\n");
        }
        printf("\n");
    }
    free(matris); // Değerleri yazdırdıktan sonra (veya matriste sıkıntı varsa işlem yapmadan) bellekteki matris bilgisini silme
}

void GaussEleminasyon()
{
    char degiskenadi = 'a'; // Değişken tanımlama
    int N, i, j, k, sayac, flag = 0, flag2= 0; 
    double sayi, bolen, carpim, sonuc, oran;
    double ** katsayimatrisi, * sonucmatrisi;
    degisken * degiskenmatrisi;
    printf("\nGauss Eleminasyon yapılacak denklem sisteminin değişken sayısını (denklem sayısını) giriniz: \n"); // Değişken sayısı (denklem sayısı) bilgisini alma
    scanf("%d", &N);
    sonucmatrisi = (double*)calloc(N,sizeof(double)); // Gereken matrisleri oluşturma
    katsayimatrisi = (double**)calloc(N,sizeof(double*));
    for (i = 0; i < N; i++)
    {
        katsayimatrisi[i] = (double*)calloc(N,sizeof(double));
    }
    degiskenmatrisi = (degisken*)calloc(N,sizeof(degisken));
    for (i = 0; i < N; i++) // Matrislere gereken bilgileri kullanıcıdan alma
    {
        for (j = 0; j < N; j++) // Katsayı bilgilerini alma
        {
            printf("\n%d. denklemin %d. elemanının katsayı değerini giriniz: \n", (i+1), (j+1));
            scanf("%lf", &sayi);
            katsayimatrisi[i][j] = sayi;
        }
        printf("\n%d. denklemin sonucunu giriniz: \n", (i+1)); // Sonuçları alma
        scanf("%lf", &sayi);
        sonucmatrisi[i] = sayi;
        degiskenmatrisi[i].ad = degiskenadi; // Değişken bilgilerini oluşturma
        degiskenmatrisi[i].deger = 0;
        degiskenadi += 1;
    }
    printf("\n[A][X] = [C] Matris Sistemi: \n"); // [A][X] = [C] Matris Sistemini yazdırma
    for (i = 0; i < N; i++)
    {
        for (j = 0; j < N; j++)
        {
            printf("|%lf| ", katsayimatrisi[i][j]);
        }
        printf(" |%c| ", degiskenmatrisi[i].ad);
        printf(" =  |%lf|", sonucmatrisi[i]);
        printf("\n");
    }
    printf("\n");
    i = 0;
    while ((i<N) && (flag == 0)) // Katsayı matrisinde 0 sütunu veya satırı var mı? Eksik değişken veya denklem?
    {
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) //Matrisin sütunlarındaki değerleri toplama
        {
            sayac = sayac + katsayimatrisi[j][i];
            j++;
        }
        if (sayac == 0) // Sütundaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nKatsayı matrisinde tüm değerlerin 0 olduğu bir sütun bulunmaktadır. Eksik değişken sayısı!\n");
            flag = 1;
        }
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) // Matrisin satırlarındaki değerleri toplama
        {
            sayac = sayac + katsayimatrisi[i][j]; 
            j++;
        }
        if (sayac == 0) // Satırdaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nKatsayı matrisinde tüm değerlerin 0 olduğu bir satır bulunmaktadır. Eksik denklem sayısı!\n");
            flag = 1;
        }
        i++;
    }
    i = 0;
    while ((i<(N-1)) && (flag == 0)) // Aynı orana sahip satır veya sütun var mı kontrolü
    {
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = katsayimatrisi[0][i]/katsayimatrisi[0][j];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != katsayimatrisi[k][i]/katsayimatrisi[k][j])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip sütunlar bulunmaktadır. Her değer ayrı ayrı bulunamaz..\n");
            }
            j += 1;
        }
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = katsayimatrisi[i][0]/katsayimatrisi[j][0];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != katsayimatrisi[i][k]/katsayimatrisi[j][k])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip satırlar bulunmaktadır. İki veya daha fazla denklem birbirine eşittir.\n");
            }
            j += 1;
        }
        i += 1;
    }
    if (flag == 0) // Eğer önceki kontrolde hata yoksa katsayi matrisini üst üçgen matris yapmaya başlama
    {
        for (i = 0; i < N; i++) // Matristeki köşegenlerin 0 olup olmadığının kontrolü
        {
            if (katsayimatrisi[i][i] == 0.0) // Matristeki köşegenlerin 0 olup olmadığının kontrolü
            {
                j = 0;
                while ((j<N) && (katsayimatrisi[i][i] == 0.0)) // Matriste 0 olan köşegenin olduğu sütundaki 0 olmayan satırı bulma
                {
                    if (katsayimatrisi[j][i] != 0.0) // Her satırdaki denk gelen değer kontrolü
                    {
                        for (k = 0; k < (2*N); k++)
                        {
                            katsayimatrisi[i][k] = katsayimatrisi[i][k] + katsayimatrisi[j][k]; // Bulunan satırı köşegeni 0 olan satıra ekleme
                        }
                    }
                    j++;
                }
            }
        }
        for (i = 0; i < N; i++) // Kullanıcının girmiş olduğu matrisi üst üçgen matris yapma işlemi
        {
            bolen = katsayimatrisi[i][i]; // katsayimatrisi[i][i] degeri bolunme sonucu 1 olacağı için köşegen sonrası 1'e bölünme durumu olmaması için değişkene atama işlemi yapıldı.
            for (j = 0; j < N; j++)
            {
                katsayimatrisi[i][j] = katsayimatrisi[i][j] / bolen; // Matrisin satırını köşegen değerine bölme
            }
            sonucmatrisi[i] = sonucmatrisi[i] / bolen; // Sonuç değerini elimizdeki işleme göre güncelleme
            for (k = i; k < N; k++) // Alt satırların elimizdeki köşegene göre sıfırlama, satır gezme
            {
                if (k != i) // Köşegenin olduğu satırı sıfırlamamak için kontrol
                {
                    carpim = katsayimatrisi[k][i]; // Çıkarma işleminde katsayimatrisi[k][i] 1 olunca çarpmada etkisiz eleman olmaması için carpim adlı degiskende tutuyoruz.
                    for (j = 0; j < N; j++) // Sütun gezme
                    {
                        katsayimatrisi[k][j] -= (katsayimatrisi[i][j] * carpim);
                    }
                    sonucmatrisi[k] -= (sonucmatrisi[i] * carpim); // Sonuc değerini elimizdeki değere göre güncelleme
                }
            }
        }
        printf("\nYeni [A][X] = [C] Matris Sistemi: \n"); // Yeni [A][X] = [C] Matris Sistemini yazdırma
        for (i = 0; i < N; i++)
        {
            for (j = 0; j < N; j++)
            {
                printf("|%lf| ", katsayimatrisi[i][j]);
            }
            printf(" |%c| ", degiskenmatrisi[i].ad);
            printf(" =  |%lf|", sonucmatrisi[i]);
            printf("\n");
        }
        printf("\n");
        for (i = (N-1); i > (-1); i--)
        {
            sonuc = sonucmatrisi[i]; // sonuc değişkeni ile sonucmatrisi[i] değerini sabit tutarız
            for (j = i; j < N; j++)
            {
                sonuc = sonuc - (degiskenmatrisi[j].deger * katsayimatrisi[i][j]); // Denklemde yerine koyma ile değişken değeri bulma, başlangıç değeri 0 olduğu için bilinmeyen değer etkisiz olur.
            }
            degiskenmatrisi[i].deger = sonuc;
        }
        printf("\n[X] matrisi ve değerleri: \n"); // [X] matrisi ve değerlerini yazdırma
        for (i = 0; i < N; i++)
        {
            printf("|%c|    =   |%lf| \n", degiskenmatrisi[i].ad, degiskenmatrisi[i].deger);   
        }
        printf("\n");
    }
    free(katsayimatrisi); // Oluşturulan matrisleri bellekten silme işlemi
    free(degiskenmatrisi);
    free(sonucmatrisi);
}

void GaussSeidal()
{
    char degiskenadi = 'a'; // Değişken tanımlama
    int N, i, j, k, l, sayac, satir, flag = 0, flag2 = 0, flag3 = 0; 
    double sayi, epsilon, sonuc, eski, kontrol, oran;
    double ** katsayimatrisi, **islemmatrisi, **asilmatris, * sonucmatrisi, * asilsonucmatrisi, * fark;
    degisken * degiskenmatrisi;
    printf("\nGauss Seidal yapılacak denklem sisteminin değişken sayısını (denklem sayısını) giriniz: \n"); // Değişken sayısı (denklem sayısı) bilgisini alma
    scanf("%d", &N);
    sonucmatrisi = (double*)calloc(N,sizeof(double)); // Gereken matrisleri oluşturma
    asilsonucmatrisi = (double*)calloc(N,sizeof(double));
    fark = (double*)calloc(N,sizeof(double));
    katsayimatrisi = (double**)calloc(N,sizeof(double*));
    for (i = 0; i < N; i++)
    {
        katsayimatrisi[i] = (double*)calloc(N,sizeof(double));
    }
    asilmatris = (double**)calloc(N,sizeof(double*));
    for (i = 0; i < N; i++)
    {
        asilmatris[i] = (double*)calloc(N,sizeof(double));
    }
    islemmatrisi = (double**)calloc(N,sizeof(double*));
    for (i = 0; i < N; i++)
    {
        islemmatrisi[i] = (double*)calloc(N,sizeof(double));
    }
    degiskenmatrisi = (degisken*)calloc(N,sizeof(degisken));
    for (i = 0; i < N; i++) // Matrislere gereken bilgileri kullanıcıdan alma
    {
        for (j = 0; j < N; j++) // Katsayı bilgilerini alma
        {
            printf("\n%d. denklemin %d. elemanının katsayı değerini giriniz: \n", (i+1), (j+1));
            scanf("%lf", &sayi);
            katsayimatrisi[i][j] = sayi;
            islemmatrisi[i][j] = sayi;
        }
        printf("\n%d. denklemin sonucunu giriniz: \n", (i+1)); // Sonuçları alma
        scanf("%lf", &sayi);
        sonucmatrisi[i] = sayi;
    }
    for (i = 0; i < N; i++) // Değişken başlangıç bilgilerini oluşturma
    {
        degiskenmatrisi[i].ad = degiskenadi; 
        printf("\n%c değişkeni için başlangıç değeri giriniz: \n", degiskenadi);
        scanf("%lf", &sayi);
        degiskenmatrisi[i].deger = sayi;
        degiskenadi += 1;
    }
    printf("\nEpsilon bilgisi giriniz: \n");
    scanf("%lf", &epsilon);
    printf("\n[A][X] = [C] Matris Sistemi: \n"); // [A][X] = [C] Matris Sistemini yazdırma
    for (i = 0; i < N; i++)
    {
        for (j = 0; j < N; j++)
        {
            printf("|%lf| ", katsayimatrisi[i][j]);
        }
        printf(" |%c| ", degiskenmatrisi[i].ad);
        printf(" =  |%lf|", sonucmatrisi[i]);
        printf("\n");
    }
    printf("\n");
    i = 0;
    while ((i<N) && (flag == 0)) // Katsayı matrisinde 0 sütunu veya satırı var mı? Eksik değişken veya denklem?
    {
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) //Matrisin sütunlarındaki değerleri toplama
        {
            sayac = sayac + katsayimatrisi[j][i];
            j++;
        }
        if (sayac == 0) // Sütundaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nKatsayı matrisinde tüm değerlerin 0 olduğu bir sütun bulunmaktadır. Eksik değişken sayısı!\n");
            flag = 1;
        }
        sayac = 0;
        j = 0;
        while ((j<N) && (sayac == 0)) // Matrisin satırlarındaki değerleri toplama
        {
            sayac = sayac + katsayimatrisi[i][j]; 
            j++;
        }
        if (sayac == 0) // Satırdaki değerlerin toplamının 0 olup olmadığının kontrolü
        {
            printf("\nKatsayı matrisinde tüm değerlerin 0 olduğu bir satır bulunmaktadır. Eksik denklem sayısı!\n");
            flag = 1;
        }
        i++;
    }
    i = 0;
    while ((i<(N-1)) && (flag == 0)) // Aynı orana sahip satır veya sütun var mı kontrolü
    {
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = katsayimatrisi[0][i]/katsayimatrisi[0][j];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != katsayimatrisi[k][i]/katsayimatrisi[k][j])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip sütunlar bulunmaktadır. Her değer ayrı ayrı bulunamaz..\n");
            }
            j += 1;
        }
        j = i+1;
        while ((j<N) && (flag == 0))
        {
            oran = katsayimatrisi[i][0]/katsayimatrisi[j][0];
            k = 1;
            flag2 = 0;
            while (k < N)
            {
                if (oran != katsayimatrisi[i][k]/katsayimatrisi[j][k])
                {
                    flag2 = 1;
                }
                k += 1;
            }
            if (flag2 == 0)
            {
                flag = 1;
                printf("\nAynı orana sahip satırlar bulunmaktadır. İki veya daha fazla denklem birbirine eşittir.\n");
            }
            j += 1;
        }
        i += 1;
    }
    if (flag == 0) // Eksik denklem veya değişken yoksa Gauss Seidal yöntemini uygulamaya başlama
    {
        for (i = 0; i < N; i++) // Köşegen çarpımı maksimum olan matrisi bulma
        {
            satir = 0;
            for (j = i; j < N; j++)
            {
                if (fabs(islemmatrisi[satir][i])<fabs(islemmatrisi[j][i])) // Elimizdeki değerden büyük değer var mı
                {
                    flag2 = 0; // Döngüde sıkıntı olmaması için flag2 = 0 yaparız
                    for (k = i; k < N; k++)
                    {
                        if (fabs(islemmatrisi[j][i])<fabs(islemmatrisi[j][k])) // Yeni satırda elimizdeki değerden büyük değer var mı
                        {
                            flag3 = 0;
                            for (l = i; l < N; l++)
                            {
                                if (fabs(islemmatrisi[j][k])<fabs(islemmatrisi[l][k])) // Büyük değerin olduğu sütunda daha büyük değer var mı, varsa elimizdeki satırı kullanabiliriz.
                                {
                                    flag3 = 1;
                                }
                            }
                            if (flag3 == 0) // flag3 == 0 ise daha büyük değer yoktur, kullanamayız. 
                            {
                                flag2 = 1;
                            }
                            else
                            {
                                flag2 = 0;
                            }
                        }
                    }
                    if (flag2 == 0)
                    {
                        satir = j; // Yeni satırı değişkene kaydetme
                    }
                }
            }
            for (k = 0; k < N; k++) // asilmatris'e değerleri geçirme
            {
                asilmatris[i][k] = katsayimatrisi[satir][k];
            }
            asilsonucmatrisi[i] = sonucmatrisi[satir];
            for (k = 0; k < N; k++) // islemmatrisii'nin kullandığımız satır ve sütunun sıfırlama
            {
                islemmatrisi[satir][k] = 0.0;
                islemmatrisi[k][i] = 0.0;
            }
        }
        
        printf("\nKöşegen Çarpımı Maksimum olan [A][X] = [C] Matris Sistemi: \n"); // [A][X] = [C] Matris Sistemini yazdırma
        for (i = 0; i < N; i++)
        {
            for (j = 0; j < N; j++)
            {
                printf("|%lf| ", asilmatris[i][j]);
            }
            printf(" |%c| ", degiskenmatrisi[i].ad);
            printf(" =  |%lf|", asilsonucmatrisi[i]);
            printf("\n");
        }
        printf("\n");
        flag2 = 0;
        sayac = 0;
        while (flag2 == 0) // flag2 ile epsilon değer kontrolü yapılacak, while döngüsü ile değişken değerleri bulunacak
        {
            sayac = sayac + 1; // İterasyon sayısı için kullanıldı.
            printf("\n%d. İterasyon: \n", sayac);
            for (i = 0; i < N; i++) // Tüm değişkenlerin değerlerini sırayla bulmak için for döngüsü
            {
                sonuc = asilsonucmatrisi[i]; // Diğer değişkenlerin denklem sonucuna etkisini tutmak için sonuc değişkeni kullanıldı
                for (j = 0; j < N; j++) // Diğer değişkenleri teker teker denklemin ters tarafına atıyoruz, katsayıları ile birlikte
                {
                    if (j != i) // Kullandığımız değişkeni denklemin karşısına atmamak için kontrol
                    {
                        sonuc = sonuc - (asilmatris[i][j]*degiskenmatrisi[j].deger);
                    }
                }
                eski = degiskenmatrisi[i].deger; // Farkı bulmak için eski isimli değişken ile eski değer tutuldu.
                degiskenmatrisi[i].deger = sonuc / asilmatris[i][i]; // sonuc değişkeninde tutulan değeri değişkenimizin katsayısına bölüyoruz.
                printf("%c = %lf\t", degiskenmatrisi[i].ad, degiskenmatrisi[i].deger);
                fark[i] = eski - degiskenmatrisi[i].deger; // Farkları fark isimli matriste tutuyoruz.
            }
            kontrol = 0; // Tüm değişkenlerin deltax değerlerinin epsilondan küçük olup olmadığının kontrolü için kullanıldı. Her döngüde sıfırlanır.
            for (i = 0; i < N; i++)
            {
                if (fark[i] <= epsilon) // Farklar epsilondan küçükse kontrol değişkeni değeri 1 artar.
                {
                    kontrol = kontrol + 1;
                }
            }
            if (kontrol == N) // kontrol değişkenin değeri değişken sayısına eşit olursa tüm değişkenler şartı sağlamış olur.
            {
                flag2 = 1;
            }
            printf("\n");
        }
        printf("\nElde edilen değerler:\n"); // Son değişken değerlerini yazdırma
        for (i = 0; i < N; i++)
        {
            printf("%c = %lf\t", degiskenmatrisi[i].ad, degiskenmatrisi[i].deger);
        }
    }
    free(katsayimatrisi); // Oluşturulan matrisleri bellekten silme işlemi
    free(degiskenmatrisi);
    free(sonucmatrisi);
    free(islemmatrisi);
    free(asilmatris);
    free(asilsonucmatrisi);
    free(fark);
}

void simpson13()
{
    int parcasayisi, i; // Değişken tanımlama
    double xbas, xson, h, toplam = 0;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Matris oluşturma
    printf("\nKullanılacak denklemi giriniz: \n"); // Kullanıcıdan bilgileri alma
    scanf("%s", denklem);
    printf("\nBaşlangıç ve bitiş değerlerini giriniz: \n");
    printf("\nBaşlangıç:\t");
    scanf("%lf", &xbas);
    printf("\n\nBitiş:\t");
    scanf("%lf", &xson);
    printf("\n\nAyrılacak parça sayısını giriniz: \n");
    scanf("%d", &parcasayisi);
    h = (xson - xbas) / parcasayisi; // h değerini bulma
    for (i = 0; i < (parcasayisi+1); i++) // for döngüsü içinde (y0 + 4y1 + 2y2 + 4y3 + 2y4 + ... + yn) toplamını bulma
    {
        if (i == 0) // İlk eleman kontrolü
        {
            toplam += denklemSonuc(denklem, xbas);
        }
        else if (i == parcasayisi) // Son eleman kontrolü
        {
            toplam += denklemSonuc(denklem, xbas);
        }
        
        else if ((i%2) == 1) // ya değerindeki a tek sayı mı kontrolü
        {
            toplam += 4*(denklemSonuc(denklem, xbas));
        }
        else if ((i%2) == 0) // ya değerindeki a çift sayı mı kontrolü
        {
            toplam += 2*(denklemSonuc(denklem, xbas));
        }
        xbas += h;
    }
    toplam = toplam * (h/3); // Toplamı h/3 ile çarpma
    printf("\nİntegralin sonucu yaklaşık %lf değeridir.\n", toplam); // Sonucu yazdırma
    free(denklem); // Bellekteki matrisi silme
}

void simpson38()
{
    int parcasayisi, i; // Değişken tanımlama
    double xbas, xson, h, fark, toplam = 0;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Matris oluşturma
    printf("\nKullanılacak denklemi giriniz: \n"); // Kullanıcıdan bilgileri alma
    scanf("%s", denklem);
    printf("\nBaşlangıç ve bitiş değerlerini giriniz: \n");
    printf("\nBaşlangıç:\t");
    scanf("%lf", &xbas);
    printf("\n\nBitiş:\t");
    scanf("%lf", &xson);
    printf("\n\nAyrılacak parça sayısını giriniz: \n");
    scanf("%d", &parcasayisi);
    fark = (xson - xbas) / parcasayisi; // fark değerini bulma (b-a) değeri
    h = fark/3; // b ile a arasındaki x değerleri için kullanılacak
    for (i = 0; i < parcasayisi; i++) // for döngüsü içinde (b-a)*(f(x0) + 3f(x1) + 3f(x2) + f(x3)) değerlerini toplama ekleme
    {
        toplam += fark*(denklemSonuc(denklem, xbas) + 3*denklemSonuc(denklem, xbas+h) + 3*denklemSonuc(denklem, xbas+(2*h)) + denklemSonuc(denklem, xbas+(3*h)));
        xbas += fark; // Sonraki toplama geçmek için fark kadar arttırma
    }
    toplam = toplam / 8; // Toplamı 8 ile bölme (Her for döngüsü bölü 8'i dağıtmış olacağız.)
    printf("\nİntegralin sonucu yaklaşık %lf değeridir.\n", toplam); // Sonucu yazdırma
    free(denklem); // Bellekteki matrisi silme
}

void trapez()
{
    int parcasayisi, i; // Değişken tanımlama
    double xbas, xson, h, toplam = 0;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char)); // Denklem tanımlama
    printf("\nKullanılacak denklemi giriniz: \n"); // Kullanıcıdan bilgileri alma
    scanf("%s", denklem);
    printf("\nBaşlangıç ve bitiş değerlerini giriniz: \n");
    printf("\nBaşlangıç:\t");
    scanf("%lf", &xbas);
    printf("\n\nBitiş:\t");
    scanf("%lf", &xson);
    printf("\n\nAyrılacak parça sayısını giriniz: \n");
    scanf("%d", &parcasayisi);
    h = (xson - xbas) / parcasayisi; // h değerini bulma
    for (i = 0; i < parcasayisi; i++) // for döngüsünde her bir parçayı ekleme (y0+y1)+(y1+y2)+(y2+y3)... şeklinde
    {
        toplam += (denklemSonuc(denklem, xbas)*h)/2;
        xbas += h;
        toplam += (denklemSonuc(denklem, xbas)*h)/2;
    }
    printf("\nİntegralin sonucu yaklaşık %lf değeridir.\n", toplam); // Sonucu yazdırma
    free(denklem); // Matrisi bellekten silme
}

void GregoryNewton()
{
    int elemansayisi, sutunsayisi = 2, i, j, sayac, satirsayisi, deltasayisi = 0; // Değişken tanımlama
    float deger, istenilen, sonuc = 0, yedek = 1;
    float ** fmatris, *xmatris, *fxmatris;
    printf("\nf fonksiyonun kaç elemanı biliniyor: \n"); // f fonksiyonundaki bilinen değer sayısını öğrenme
    scanf("%d", &elemansayisi);
    fmatris = (float**)calloc(elemansayisi,sizeof(float*)); // Gereken matrislerin tanımını yapma
    for (i = 0; i < elemansayisi; i++)
    {
        fmatris[i] = (float*)calloc(sutunsayisi,sizeof(float)); // Şu anlık x ve f(x) bilindiği için 2 tane yer açılır.
    }
    xmatris = (float*)calloc(elemansayisi, sizeof(float));
    fxmatris = (float*)calloc(elemansayisi, sizeof(float));
    for (i = 0; i < elemansayisi; i++) // Değerleri alma
    {
        for (j = 0; j < sutunsayisi; j++)
        {
            if (j == 0) // x değerini alma
            {
                printf("\n%d. x değerini yazınız: \n", (i+1));
                scanf("%f", &deger);
                fmatris[i][j] = deger;
                xmatris[i] = deger;
            }
            if (j == 1) // f(x) değerini alma
            {
                printf("\n%d. f(x) değerini yazınız: \n", (i+1));
                scanf("%f", &deger);
                fmatris[i][j] = deger;
                fxmatris[i] = deger;
            }
        }
    }
    printf("\nHangi x değeri için sonuç isteniliyor: \n");
    scanf("%f", &istenilen);
    printf("\nElimizdeki değerler: \n"); // Elimizdeki x ve f(x) değerlerini yazdırma
    for (i = 0; i < sutunsayisi; i++)
    {
        if (i == 0)
        {
            printf("x:\t");
        }
        if (i == 1)
        {
            printf("f(x):\t");
        }
        
        for (j = 0; j < elemansayisi; j++)
        {
            printf("|%f|\t\t", fmatris[j][i]);
        }
        printf("\n");
    }
    printf("\n");
    for (i = 1; i < sutunsayisi; i++) // Farkların aynı olduğu noktaya kadar matrisin sütunlarını genişletme
    {
        if (i != elemansayisi)
        {
            sayac = 0; // Son sütundaki matrislerin arasındaki farkların toplamını bulma
            for (j = 0; j < (elemansayisi - i); j++) // elemansayisi - i ile sütun dışına çıkmamayı sağlıyoruz.
            {
                sayac = sayac + (fmatris[j+1][i] - fmatris[j][i]);
            }
            if (sayac != 0) // sayac 0'dan farklıysa yeni sütun eklememiz gerekir.
            {
                sutunsayisi += 1; // sutunsayisi 1 arttırma
                fmatris[i] = realloc(fmatris[i],sutunsayisi*sizeof(float)); // Yeni sütunları realloc ile tanımlama
                for (j = 0; j < elemansayisi; j++)
                {
                    if (j < (elemansayisi-i)) // Sütunun dışına çıkmamak için elemansayisi - i 'ye kadar yaparız
                    {
                        fmatris[j][sutunsayisi-1] = (fmatris[j+1][sutunsayisi-2]) - (fmatris[j][sutunsayisi-2]); // Önceki sütundaki iki değeri çıkarıp yeni sütuna yazma
                    }
                }
                deltasayisi += 1;
            }
        }
    }
    printf("\nElimizdeki tüm değerler: \n"); // Elimizdeki tüm değerleri yazdırma
    satirsayisi = elemansayisi;
    for (i = 0; i < sutunsayisi; i++)
    {
        if (i == 0)
        {
            printf("x:\t");
        }
        if (i == 1)
        {
            printf("f(x):\t");
        }
        if (i > 1)
        {
            printf("Δ%df:\t", i-1);
        }
        if (i == 0)
        {
            for (j = 0; j < satirsayisi; j++)
            {
                printf("|%f|\t", xmatris[j]);
            }
        }
        else if (i == 1)
        {
            for (j = 0; j < satirsayisi; j++)
            {
                printf("|%f|\t", fxmatris[j]);
            }
        }
        else
        {
            for (j = 0; j < satirsayisi; j++)
            {
                printf("|%f|\t", fmatris[j][i]);
            }
        }
        if (i != 0)
        {
            satirsayisi -= 1;
        }
        printf("\n");
    }
    printf("\nElde ettiğimiz işlem:\n"); // Elde etmiş olduğumuz denklemi ekrana yazdırma
    printf("%f ",fmatris[0][1]);
    for (i = 0; i < deltasayisi; i++) // f0'dan sonraki işlemleri döngü halinde yazma
    {
        printf("+ ");
        printf("(%f.",fmatris[0][i+2]);
        for (j = 0; j < i+1; j++) // x-x0 , x-x1 gibi işlemleri for içi for ile yazdırma
        {
            printf("(x-(%f))", xmatris[j]);
            if (j != i+1)
            {
                printf("."); // Son işlem değilse çarpma olduğunu belirtmek için nokta koyma
            }
        }
        printf("/(%f.", pow(fmatris[1][0]-fmatris[0][0], i+1));
        printf("%d) ", faktoriyel(i+1));
    }
    printf("\n\n"); // İstenilen x değeri için sonucu bulma ve ekrana yazdırma
    sonuc += fmatris[0][1];
    for (i = 0; i < deltasayisi; i++)
    {
        yedek = 1; // yedek değişkeni ile çarpma ve bölme işlemlerinin sonuçlarını tutup en son sonuc değişkenine ekleriz.
        yedek = yedek * fmatris[0][i+2]; // Δf değerlerini çarpma
        for (j = 0; j < i+1; j++) // x-x0 değerlerini bulup çarpma
        {
            yedek = yedek * (istenilen - xmatris[j]);
        }
        yedek = yedek / pow(xmatris[1]-xmatris[0], i+1); // Bölüm durumdaki h'ı yedek değişkenine uygulama
        yedek = yedek / faktoriyel(i+1);
        sonuc += yedek;
    }
    printf("f(%f) = %f\n", istenilen, sonuc); // Sonuç yazdırma
    free(fmatris); // Kullanılan matrisi bellekten silme
    free(xmatris);
    free(fxmatris);
}

int main()
{
    int menu = 11, menuic = 0, menuic2 = 0, dizikontrol = 0;
    double x, h, turev;
    char *denklem;
    denklem = (char*)calloc(500, sizeof(char));
    while (menu != 0)
    {
        menuic = 0;
        printf("\nYapmak istediğiniz işlemi seçiniz:\n1. Bisection\n2. Regula-Falsi\n3. Newton-Raphson\n4. Matris Tersi\n5. Gauss Eleminasyon\n6. Gauss Seidal\n7. Sayısal Türev\n8. Simpson Yöntemi\n9. Trapez Yöntemi\n10. Değişken Dönüşümsüz Gregory Newton Enterpolasyonu\n0. Çıkış\n\nDeğer:\t");
        scanf("%d", &menu);
        if (menu == 1)
        {
            while (menuic != 2)
            {
                printf("\nBisection Yöntemi Başlatıldı.\n");
                bisection();
                printf("\nBisection Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Bisection yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Bisection yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 2)
        {
            while (menuic != 2)
            {
                printf("\nRegula-Falsi Yöntemi Başlatıldı.\n");
                regulaFalsi();
                printf("\nRegula-Falsi Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Regula-Falsi yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Regula-Falsi yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 3)
        {
            while (menuic != 2)
            {
                printf("\nNewton-Raphson Yöntemi Başlatıldı.\n");
                newtonRaphson();
                printf("\nNewton-Raphson Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Newton-Raphson yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Newton-Raphson yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 4)
        {
            while (menuic != 2)
            {
                printf("\nMatris Tersi Alma Başlatıldı.\n");
                matrisTersi();
                printf("\nMatris Tersi Alma başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Matris Tersi Alma kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Matris Tersi Alma kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 5)
        {
            while (menuic != 2)
            {
                printf("\nGauss Eleminasyon Yöntemi Başlatıldı.\n");
                GaussEleminasyon();
                printf("\nGauss Eleminasyon Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Gauss Eleminasyon yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Gauss Eleminasyon yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 6)
        {
            while (menuic != 2)
            {
                printf("\nGauss Seidal Yöntemi Başlatıldı.\n");
                GaussSeidal();
                printf("\nGauss Seidal Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Gauss Seidal yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Gauss Seidal yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 7)
        {
            dizikontrol = 1;
            while (menuic != 2)
            {
                menuic2 = 0;
                printf("\nSayısal Türev Yöntemi Başlatıldı.\n");
                printf("\nKullanılacak Denklemi Giriniz:\n");
                scanf("%s", denklem);
                printf("\nx değerini giriniz:\n");
                scanf("%lf", &x);
                printf("\nh değerini giriniz:\n");
                scanf("%lf", &h);
                while (menuic2 == 0)
                {
                    printf("\nYapmak istediğiniz işlemi seçiniz:\n1. İleri Fark Türev\n2. Geri Fark Türev\n3. Merkezi Fark Türev\n");
                    scanf("%d", &menuic2);
                    if (menuic2 == 1)
                    {
                        turev = ileriTurev(x, h, denklem);
                        printf("\nTürev Sonucu: %lf\n", turev);
                    }
                    else if (menuic2 == 2)
                    {
                        turev = geriTurev(x, h, denklem);
                        printf("\nTürev Sonucu: %lf\n", turev);
                    }
                    else if (menuic2 == 3)
                    {
                        turev = merkeziTurev(x, h, denklem);
                        printf("\nTürev Sonucu: %lf\n", turev);
                    }
                    else
                    {
                        printf("\nLütfen geçerli bir değer giriniz.\n");
                        menuic2 = 0;
                    }
                }
                printf("\nSayısal Türev Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Sayısal Türev yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Sayısal Türev yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 8)
        {
            while (menuic != 2)
            {
                menuic2 = 0;
                printf("\nSimpson Yöntemi Başlatıldı.\n");
                while (menuic2 == 0)
                {
                    printf("\nYapmak istediğiniz işlemi seçiniz:\n1. 1/3 Simpson\n2. 3/8 Simpson\n");
                    scanf("%d", &menuic2);
                    if (menuic2 == 1)
                    {
                        simpson13();
                    }
                    else if (menuic2 == 2)
                    {
                        simpson38();
                    }
                    else
                    {
                        printf("\nLütfen geçerli bir değer giriniz.\n");
                        menuic2 = 0;
                    }
                }
                printf("\nSimpson Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Simpson yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Simpson yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 9)
        {
            while (menuic != 2)
            {
                printf("\nTrapez Yöntemi Başlatıldı.\n");
                trapez();
                printf("\nTrapez Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Trapez yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Trapez yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu == 10)
        {
            while (menuic != 2)
            {
                printf("\nDeğişken Dönüşümsüz Gregory Newton Yöntemi Başlatıldı.\n");
                GregoryNewton();
                printf("\nDeğişken Dönüşümsüz Gregory Newton Yöntemi başarıyla gerçekleştirildi.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Değişken Dönüşümsüz Gregory Newton yöntemini kullan\n2. Ana Menüye dön\n");
                scanf("%d", &menuic);
                while ((menuic < 1) || (menuic > 2))
                {
                    printf("Geçersiz değer girildi. Lütfen geçerli değer giriniz.\nYapmak istediğiniz işlemi seçiniz:\n1. Tekrar Değişken Dönüşümsüz Gregory Newton yöntemini kullan\n2. Ana Menüye dön\n");
                }
            }
        }
        else if (menu != 0)
        {
            printf("\nLütfen geçerli bir değer giriniz.\n");
        }
    }
    printf("\nProgram Kapatılıyor...\n");
    return 0;
}