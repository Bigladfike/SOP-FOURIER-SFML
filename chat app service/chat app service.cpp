

#include <SFML/Graphics.hpp>
#include <vector>
#include <cmath>
#include <string>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <complex>


const double PI = 3.14159265358979323846;
const double T = 2.0;                 // Periode (sekunder)
const double dt = 0.002;              // sampling i tid (sek)
const int SAMPLE_COUNT = int(T / dt); // antal samples per periode
const int WINDOW_W = 1100;
const int WINDOW_H = 600;
const float MARGIN_LEFT = 70.0f;
const float MARGIN_RIGHT = 20.0f;
const float MARGIN_TOP = 40.0f;
const float MARGIN_BOTTOM = 120.0f;


const sf::Color BG_COLOR(30, 30, 30);
const sf::Color AXIS_COLOR(200, 200, 200);
const sf::Color ORIGINAL_COLOR(80, 160, 255);
const sf::Color APPROX_COLOR(255, 120, 80);
const sf::Color TEXT_COLOR(230, 230, 230);


enum WaveType { SQUARE = 0, TRIANGLE = 1, SAWTOOTH = 2 };

double wave_sample(WaveType type, double t) {
    
    double tt = t;
    while (tt < -T / 2) tt += T;
    while (tt >= T / 2) tt -= T;
    if (type == SQUARE) {
        if (std::abs(tt) <= T / 4.0) return 1.0;
        else return 0.0;
    }
    else if (type == TRIANGLE) {
        
        return 1.0 - (2.0 * std::abs(tt) / T); 
    }
    else {
        double x = (tt + T / 2.0) / T; 
        return 1.0 * x; 
    }
}

struct ComplexFourier {
    std::vector<std::complex<double>> c; 
    int N;
};

ComplexFourier compute_complex_coeffs(WaveType type, int N) {
    ComplexFourier out;
    out.c.resize(2 * N + 1);
    out.N = N;

    std::vector<double> t(SAMPLE_COUNT);
    std::vector<double> f(SAMPLE_COUNT);
    double start = -T / 2.0;
    for (int i = 0; i < SAMPLE_COUNT; i++) {
        t[i] = start + i * dt;
        f[i] = wave_sample(type, t[i]);
    }

    // Simpson integration
    for (int n = -N; n <= N; n++) {
        std::complex<double> sum = 0.0;

        // Simpson kræver SAMPLE_COUNT-1 (antal segmenter) lige
        for (int i = 0; i < SAMPLE_COUNT - 2; i += 2) {
            double tt0 = t[i];
            double tt1 = t[i + 1];
            double tt2 = t[i + 2];

            std::complex<double> e0 = std::exp(std::complex<double>(0, -2.0 * PI * n * tt0 / T));
            std::complex<double> e1 = std::exp(std::complex<double>(0, -2.0 * PI * n * tt1 / T));
            std::complex<double> e2 = std::exp(std::complex<double>(0, -2.0 * PI * n * tt2 / T));

            sum += (f[i] * e0 + 4.0 * f[i + 1] * e1 + f[i + 2] * e2) * dt / 3.0;
        }

        out.c[n + N] = sum / T;
    }

    return out;
}


std::vector<double> reconstruct_complex(const ComplexFourier& cf, const std::vector<double>& tvec) {
    std::vector<double> y(tvec.size(), 0.0);
    for (size_t i = 0; i < tvec.size(); i++) {
        std::complex<double> s = 0.0;
        for (int n = -cf.N; n <= cf.N; n++) {
            std::complex<double> c_n = cf.c[n + cf.N];
            s += c_n * std::exp(std::complex<double>(0, 2.0 * PI * n * tvec[i] / T));
        }
        y[i] = s.real(); 
    }
    return y;
}

double mean(const std::vector<double>& v) {
    double s = 0; for (auto& x : v) s += x; return s / v.size();
}
double variance(const std::vector<double>& v, double mu) {
    double s = 0; for (auto& x : v) { double d = x - mu; s += d * d; } return s / v.size();
}
double mse(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0; for (size_t i = 0;i < a.size();++i) { double d = a[i] - b[i]; s += d * d; } return s / a.size();
}

sf::Vector2f sampleToScreen(int idx, double val, int sampleCount, const sf::FloatRect& area, double vmin = -0.5, double vmax = 1.5) {
    float x = area.left + (float(idx) / float(sampleCount - 1)) * area.width;
    double clipped = std::max(vmin, std::min(vmax, val));
    float y = area.top + (1.0f - float((clipped - vmin) / (vmax - vmin))) * area.height;
    return { x,y };
}

int main() {
    sf::RenderWindow window(sf::VideoMode(WINDOW_W, WINDOW_H), "Fourier-visualisering (SFML) - dansk");
    window.setFramerateLimit(60);

    sf::Font font;
    std::string fontPath = "Arial.ttf";
    if (!font.loadFromFile(fontPath)) {
        std::cerr << "Fejl: kunne ikke loade font '" << fontPath << "'. Læg en TTF font i samme mappe og kald den " << fontPath << "\n";
        return 1;
    }

    sf::Text infoText("", font, 14);
    infoText.setFillColor(TEXT_COLOR);
    infoText.setPosition(12, 8);

    sf::Text formulaText("", font, 16);
    formulaText.setFillColor(TEXT_COLOR);
    formulaText.setPosition(12, WINDOW_H - 160);

  
    sf::FloatRect plotArea(MARGIN_LEFT, MARGIN_TOP, WINDOW_W - MARGIN_LEFT - MARGIN_RIGHT, WINDOW_H - MARGIN_TOP - MARGIN_BOTTOM);
    
    std::vector<double> tvec(SAMPLE_COUNT);
    double start = -T / 2.0;
    for (int i = 0;i < SAMPLE_COUNT;i++) tvec[i] = start + i * dt;

    WaveType current = SQUARE;
    int currentN = 3; // antal led (harmonier)
    int maxN = 300;
    bool showFormula = true;

    std::vector<double> orig(SAMPLE_COUNT);
    for (int i = 0;i < SAMPLE_COUNT;i++) orig[i] = wave_sample(current, tvec[i]);

    ComplexFourier coeffs = compute_complex_coeffs(current, maxN);
    std::vector<double> approx = reconstruct_complex(coeffs, tvec);

    sf::Text xLabel("Tid (t)", font, 14);
    xLabel.setFillColor(TEXT_COLOR);
    xLabel.setPosition(plotArea.left + plotArea.width - 50, plotArea.top + plotArea.height + 5);
    window.draw(xLabel);

    sf::Text yLabel("Amplitude", font, 14);
    yLabel.setFillColor(TEXT_COLOR);
    yLabel.setPosition(plotArea.left - 60, plotArea.top - 20);
    window.draw(yLabel);

    // main loop
    while (window.isOpen()) {


        sf::Event e;
        while (window.pollEvent(e)) {
            if (e.type == sf::Event::Closed) window.close();
            if (e.type == sf::Event::KeyPressed) {
                if (e.key.code == sf::Keyboard::Escape) window.close();
                else if (e.key.code == sf::Keyboard::Num1) { current = SQUARE; }
                else if (e.key.code == sf::Keyboard::Num2) { current = TRIANGLE; }
                else if (e.key.code == sf::Keyboard::Num3) { current = SAWTOOTH; }
                else if (e.key.code == sf::Keyboard::Up) {
                    currentN = std::min(maxN, currentN + 1);
                    coeffs = compute_complex_coeffs(current, currentN);
                    approx = reconstruct_complex(coeffs, tvec);
                }
                else if (e.key.code == sf::Keyboard::Down) {
                    currentN = std::max(0, currentN - 1);
                    coeffs = compute_complex_coeffs(current, currentN);
                    approx = reconstruct_complex(coeffs, tvec);
                }
                else if (e.key.code == sf::Keyboard::F) { showFormula = !showFormula; }
                else if (e.key.code == sf::Keyboard::R) {
                    currentN = 1;
                }

                coeffs = compute_complex_coeffs(current, currentN);
                approx = reconstruct_complex(coeffs, tvec);
                for (int i = 0;i < SAMPLE_COUNT;i++) { orig[i] = wave_sample(current, tvec[i]); }
            }
            if (e.type == sf::Event::MouseWheelScrolled) {
                if (e.mouseWheelScroll.delta > 0) currentN = std::min(maxN, currentN + 1);
                else currentN = std::max(0, currentN - 1);

                coeffs = compute_complex_coeffs(current, currentN);
                approx = reconstruct_complex(coeffs, tvec);
            }
        }


        double mu = mean(orig);
        double var = variance(orig, mu);
        double err = mse(orig, approx);
        double explained = (var > 1e-12) ? (1.0 - err / var) : 1.0;
        explained = std::max(0.0, std::min(1.0, explained));

        std::ostringstream oss;
        oss << std::fixed << std::setprecision(0);
        oss << "Bølgeform: ";
        if (current == SQUARE) oss << "FIRKANT (tryk 1)";
        else if (current == TRIANGLE) oss << "TREKANT (tryk 2)";
        else oss << "SAVTAK (tryk 3)";
        oss << "    |    Antal led (N): " << currentN << " (Up/Down, Mouse wheel)";
        oss << "    |    Forklaret energi: " << std::setprecision(1) << (explained * 100.0) << "%";
        oss << "\n";
        oss << "Vis forskrift: F (tænd/sluk)   |   Nulstil N: R   |   Afslut: Esc";
        infoText.setString(oss.str());

        std::string formula;
        if (showFormula) {
            if (current == SQUARE) {
                formula = "FIRKANT: f(t)=1 for |t|<=T/4, ellers 0. (centreret 50% duty)";
            }
            else if (current == TRIANGLE) {
                formula = "TREKANT: Top ved t=0 med amplitude 1, lineær til 0 ved t=+/-T/2.";
            }
            else {
                formula = "SAVTAK: Lineær tilt fra 0 ved t=-T/2 til 1 ved t=+T/2 (normaliseret 0..1).";
            }
            std::ostringstream f2;
            f2 << "\nMåling: Forklaret energi (1 - MSE/var) viser hvor stor del af signalets\n"
                << "varians der fanges af de første N harmonier (0..100%).\n";
            formula += f2.str();
        }
        else {
            formula = "(Forskrift skjult - tryk F for at vise)";
        }
        formulaText.setString(formula);

        // draw
        window.clear(BG_COLOR);
        window.draw(xLabel);
        window.draw(yLabel);

        sf::RectangleShape axisX(sf::Vector2f(plotArea.width, 1.0f));
        axisX.setPosition(plotArea.left, plotArea.top + plotArea.height * 0.5f);
        axisX.setFillColor(AXIS_COLOR);
        window.draw(axisX);

        sf::RectangleShape axisY(sf::Vector2f(1.0f, plotArea.height));
        axisY.setPosition(plotArea.left + 0.5f * plotArea.width, plotArea.top);
        axisY.setFillColor(AXIS_COLOR);
        window.draw(axisY);

        sf::VertexArray origVA(sf::LineStrip, SAMPLE_COUNT);
        for (int i = 0;i < SAMPLE_COUNT;i++) {
            sf::Vector2f p = sampleToScreen(i, orig[i], SAMPLE_COUNT, plotArea, -0.2, 1.2);
            origVA[i].position = p;
            origVA[i].color = ORIGINAL_COLOR;
        }
        window.draw(origVA);

        sf::VertexArray approxVA(sf::LineStrip, SAMPLE_COUNT);
        for (int i = 0;i < SAMPLE_COUNT;i++) {
            sf::Vector2f p = sampleToScreen(i, approx[i], SAMPLE_COUNT, plotArea, -0.2, 1.2);
            approxVA[i].position = p;
            approxVA[i].color = APPROX_COLOR;
        }
        window.draw(approxVA);

        sf::RectangleShape box1(sf::Vector2f(12, 12)); box1.setPosition(WINDOW_W - 250, 18); box1.setFillColor(ORIGINAL_COLOR); window.draw(box1);
        sf::Text t1("Original", font, 14); t1.setFillColor(TEXT_COLOR); t1.setPosition(WINDOW_W - 230, 16); window.draw(t1);
        sf::RectangleShape box2(sf::Vector2f(12, 12)); box2.setPosition(WINDOW_W - 150, 18); box2.setFillColor(APPROX_COLOR); window.draw(box2);
        sf::Text t2("Fourier-tilnærmelse", font, 14); t2.setFillColor(TEXT_COLOR); t2.setPosition(WINDOW_W - 130, 16); window.draw(t2);

        window.draw(infoText);
        window.draw(formulaText);

        sf::Text coefText("", font, 13); coefText.setFillColor(TEXT_COLOR);
        std::ostringstream coss;
        coss << std::fixed << std::setprecision(3);
        coss << "Komplekse Fourier-koefficienter (Re, Im):\n";
        int N_display = std::min(currentN, coeffs.N);
        for (int n = -N_display; n <= N_display; n++) {
            int idx = n + coeffs.N;
            std::complex<double> c = coeffs.c[idx];
            coss << "c" << n << " = (" << c.real() << ", " << c.imag() << "i)   ";
        }
        coefText.setString(coss.str());
        coefText.setPosition(12, WINDOW_H - 40);
        window.draw(coefText);


        // Vis N-led Fourier-forskrift
        sf::Text fNText("", font, 13);
        fNText.setFillColor(TEXT_COLOR);
        std::ostringstream fN;
        fN << "f_{" << currentN << "}(t) = ";
        int N_used = coeffs.N; // N brugt i compute_complex_coeffs
        for (int n = -N_used; n <= N_used; n++) {
            int idx = n + N_used; // altid indenfor bounds
            std::complex<double> c = coeffs.c[idx];
            fN << "(" << c.real() << "+" << c.imag() << "i)e^(i*" << n << "*2π t/T)";
        }
        fNText.setString(fN.str());
        fNText.setPosition(12, WINDOW_H - 70);
        window.draw(fNText);
            

        // okay jeg magter ikke flere seriøse kommentarer... progress bar go brrr
        float barW = 300;
        float barH = 16;
        sf::RectangleShape barBG(sf::Vector2f(barW, barH)); barBG.setFillColor(sf::Color(60, 60, 60));
        barBG.setPosition(WINDOW_W - barW - 20, WINDOW_H - 60);
        window.draw(barBG);
        sf::RectangleShape barFill(sf::Vector2f(barW * float(explained), barH)); barFill.setFillColor(sf::Color(120, 220, 120));
        barFill.setPosition(WINDOW_W - barW - 20, WINDOW_H - 60);
        window.draw(barFill);
        sf::Text pctText((std::to_string(int(explained * 100.0)) + " %"), font, 14);
        pctText.setFillColor(TEXT_COLOR); pctText.setPosition(WINDOW_W - 70, WINDOW_H - 62);
        window.draw(pctText);

        window.display();
    }

    return 0;
}
