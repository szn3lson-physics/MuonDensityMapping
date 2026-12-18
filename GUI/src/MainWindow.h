#pragma once

#include <QMainWindow>
#include <QStackedWidget>
#include <QPushButton>
#include <QLabel>
#include <QListWidget>
#include <filesystem>
#include <vector>

class MainWindow : public QMainWindow {
    Q_OBJECT

public:
    explicit MainWindow(QWidget *parent = nullptr);

private slots:
    // Ekran 0: Witaj! (Projekty)
    void onCreateProjectClicked();
    void onProjectSelectionChanged();
    void onNextFromWelcomeClicked();

    // Ekran 1: Dodaj dane (tylko dla nowego/pustego projektu)
    void onWizardAddFilesClicked();
    void onBackToWelcomeClicked();
    void onNextToAnalysisClicked();

    // Ekran 2: Panel obróbki danych
    void onDirectAddMoreDataClicked();
    void onQuadrupleCoincidenceClicked();

private:
    void setupWelcomePage();
    void setupImportPage();
    void setupAnalysisPage();

    void refreshProjectList(const QString &projectToSelect = QString());
    void refreshFileLists();
    bool importFilesIntoCurrentProject();

    void populateFileListWidget(QListWidget *listWidget, const std::vector<std::filesystem::path> &files);
    void confirmAndDeleteProject(const std::filesystem::path &projectPath);
    void confirmAndDeleteFile(const std::filesystem::path &filePath);

    std::vector<std::filesystem::path> getProjectDirectories() const;
    std::vector<std::filesystem::path> getSavedLogFiles() const;

    std::filesystem::path projectsRootDir_;
    std::filesystem::path currentProjectDir_;

    // Główny przełącznik ekranów (0: Witaj, 1: Dodaj dane, 2: Panel analizy)
    QStackedWidget *stackedWidget_ = nullptr;

    // Elementy Ekranu 0 (Witaj!)
    QPushButton *createProjectButton_ = nullptr;
    QListWidget *projectList_ = nullptr;
    QPushButton *welcomeNextButton_ = nullptr;

    // Elementy Ekranu 1 (Wczytywanie danych dla nowego projektu)
    QLabel *importProjectLabel_ = nullptr;
    QPushButton *addFilesButton_ = nullptr;
    QListWidget *importFileList_ = nullptr;
    QPushButton *importBackButton_ = nullptr;
    QPushButton *importNextButton_ = nullptr;

    // Elementy Ekranu 2 (Panel analizy)
    QLabel *analysisStatusLabel_ = nullptr;
    QListWidget *analysisFileList_ = nullptr;
    QPushButton *changeProjectButton_ = nullptr;
    QPushButton *addMoreDataButton_ = nullptr;
    QPushButton *quadCoincidenceButton_ = nullptr;
};