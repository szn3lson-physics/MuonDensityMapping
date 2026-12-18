#include <QApplication>
#include "MainWindow.h"

int main(int argc, char *argv[]) {
    QApplication app(argc, argv);
    app.setApplicationName("Analizator Danych Detektora");

    MainWindow window;
    window.showMaximized(); // Otwiera okno na cały ekran z zachowaniem paska systemowego

    return app.exec();
}