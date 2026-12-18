#include "MainWindow.h"

#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QFrame>
#include <QFileDialog>
#include <QMessageBox>
#include <QDialog>
#include <QLineEdit>
#include <QCoreApplication>
#include <QTimer>
#include <QRegularExpression>
#include <algorithm>

namespace fs = std::filesystem;

namespace {
// Bezpieczna konwersja QString <-> std::filesystem::path (obsługuje polskie znaki na Windows i Linux)
fs::path toFsPath(const QString &qstr) {
#ifdef _WIN32
    return fs::path(reinterpret_cast<const wchar_t *>(qstr.utf16()));
#else
    return fs::path(qstr.toStdString());
#endif
}

QString fromFsPath(const fs::path &p) {
#ifdef _WIN32
    return QString::fromStdWString(p.wstring());
#else
    return QString::fromStdString(p.string());
#endif
}
} // namespace

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent) {
    setWindowTitle("Analizator Danych Detektora");

    // Główny katalog na projekty obok pliku wykonywalnego
    fs::path appDir = toFsPath(QCoreApplication::applicationDirPath());
    projectsRootDir_ = appDir / "projekty";

    std::error_code ec;
    fs::create_directories(projectsRootDir_, ec);

    // Czarny styl GUI z białymi napisami
    setStyleSheet(R"(
        QMainWindow, QWidget, QDialog {
            background-color: #000000;
            color: #ffffff;
        }
        QFrame#Card {
            background-color: #0d0d0d;
            border: 1px solid #2b2b2b;
            border-radius: 10px;
        }
        QLabel {
            background-color: transparent;
            color: #ffffff;
        }
        QLabel#Header {
            font-size: 26px;
            font-weight: bold;
            color: #ffffff;
        }
        QLabel#SubHeader {
            font-size: 15px;
            color: #ffffff;
        }
        QLineEdit {
            background-color: #121212;
            color: #ffffff;
            border: 1px solid #3a3a3a;
            border-radius: 6px;
            padding: 10px 12px;
            font-size: 15px;
        }
        QLineEdit:focus {
            border-color: #2563eb;
        }
        QPushButton {
            font-size: 15px;
            padding: 12px 24px;
            border-radius: 6px;
            border: 1px solid #3a3a3a;
            background-color: #1a1a1a;
            color: #ffffff;
        }
        QPushButton:hover {
            background-color: #262626;
            border-color: #555555;
        }
        QPushButton#PrimaryBtn {
            background-color: #2563eb;
            color: #ffffff;
            border: none;
            font-weight: bold;
        }
        QPushButton#PrimaryBtn:hover {
            background-color: #1d4ed8;
        }
        QPushButton#PrimaryBtn:disabled {
            background-color: #1f2937;
            color: #888888;
        }
        QPushButton#DeleteBtn {
            background-color: transparent;
            color: #ffffff;
            border: 1px solid transparent;
            border-radius: 4px;
            padding: 0px;
            font-size: 14px;
            font-weight: bold;
        }
        QPushButton#DeleteBtn:hover {
            background-color: #dc2626;
            color: #ffffff;
        }
        QListWidget {
            border: 1px solid #2b2b2b;
            border-radius: 6px;
            font-size: 14px;
            padding: 4px;
            background-color: #050505;
            color: #ffffff;
            outline: none;
        }
        QListWidget::item {
            background-color: #121212;
            color: #ffffff;
            border-radius: 4px;
            margin: 2px 0px;
        }
        QListWidget::item:hover {
            background-color: #1c1c1c;
        }
        QListWidget::item:selected {
            background-color: #1d4ed8;
            color: #ffffff;
            border: 1px solid #3b82f6;
        }
        QWidget#ListRow {
            background-color: transparent;
        }
        QMessageBox {
            background-color: #0d0d0d;
            color: #ffffff;
        }
        QMessageBox QLabel {
            color: #ffffff;
            background-color: transparent;
        }
        QMessageBox QPushButton {
            background-color: #1a1a1a;
            color: #ffffff;
            border: 1px solid #3a3a3a;
            padding: 8px 18px;
            min-width: 90px;
        }
        QMessageBox QPushButton:hover {
            background-color: #2a2a2a;
        }
        QScrollBar:vertical {
            background: #0a0a0a;
            width: 10px;
            margin: 0px;
        }
        QScrollBar::handle:vertical {
            background: #333333;
            min-height: 20px;
            border-radius: 5px;
        }
        QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
            height: 0px;
        }
    )");

    stackedWidget_ = new QStackedWidget(this);
    setCentralWidget(stackedWidget_);

    setupWelcomePage();
    setupImportPage();
    setupAnalysisPage();

    refreshProjectList();

    // Zawsze startujemy od ekranu powitalnego "Witaj!" (indeks 0)
    stackedWidget_->setCurrentIndex(0);
}

void MainWindow::setupWelcomePage() {
    auto *page = new QWidget(this);
    auto *outerLayout = new QVBoxLayout(page);
    outerLayout->setAlignment(Qt::AlignCenter);

    auto *card = new QFrame(page);
    card->setObjectName("Card");
    card->setFixedWidth(640);
    card->setMinimumHeight(480);

    auto *cardLayout = new QVBoxLayout(card);
    cardLayout->setContentsMargins(36, 36, 36, 36);
    cardLayout->setSpacing(18);

    auto *titleLabel = new QLabel("Witaj!", card);
    titleLabel->setObjectName("Header");

    auto *subtitleLabel = new QLabel(
        "Utwórz nowy projekt lub wybierz istniejący z listy poniżej, aby kontynuować.",
        card
    );
    subtitleLabel->setObjectName("SubHeader");
    subtitleLabel->setWordWrap(true);

    createProjectButton_ = new QPushButton("+ Stwórz nowy projekt", card);
    createProjectButton_->setCursor(Qt::PointingHandCursor);

    projectList_ = new QListWidget(card);
    projectList_->setSelectionMode(QAbstractItemView::SingleSelection);
    projectList_->setVisible(false);

    auto *bottomBar = new QHBoxLayout();
    bottomBar->addStretch();

    welcomeNextButton_ = new QPushButton("Dalej >", card);
    welcomeNextButton_->setObjectName("PrimaryBtn");
    welcomeNextButton_->setEnabled(false);
    welcomeNextButton_->setCursor(Qt::PointingHandCursor);
    bottomBar->addWidget(welcomeNextButton_);

    cardLayout->addWidget(titleLabel);
    cardLayout->addWidget(subtitleLabel);
    cardLayout->addWidget(createProjectButton_);
    cardLayout->addWidget(projectList_, 1);
    cardLayout->addStretch();
    cardLayout->addLayout(bottomBar);

    outerLayout->addWidget(card);
    stackedWidget_->addWidget(page); // Indeks 0

    connect(createProjectButton_, &QPushButton::clicked, this, &MainWindow::onCreateProjectClicked);
    connect(projectList_, &QListWidget::itemSelectionChanged, this, &MainWindow::onProjectSelectionChanged);
    connect(welcomeNextButton_, &QPushButton::clicked, this, &MainWindow::onNextFromWelcomeClicked);
}

void MainWindow::setupImportPage() {
    auto *page = new QWidget(this);
    auto *outerLayout = new QVBoxLayout(page);
    outerLayout->setAlignment(Qt::AlignCenter);

    auto *card = new QFrame(page);
    card->setObjectName("Card");
    card->setFixedWidth(640);
    card->setMinimumHeight(480);

    auto *cardLayout = new QVBoxLayout(card);
    cardLayout->setContentsMargins(36, 36, 36, 36);
    cardLayout->setSpacing(18);

    auto *titleLabel = new QLabel("Dodaj dane", card);
    titleLabel->setObjectName("Header");

    importProjectLabel_ = new QLabel(card);
    importProjectLabel_->setObjectName("SubHeader");
    importProjectLabel_->setWordWrap(true);

    addFilesButton_ = new QPushButton("Dodaj pliki", card);
    addFilesButton_->setCursor(Qt::PointingHandCursor);

    importFileList_ = new QListWidget(card);
    importFileList_->setSelectionMode(QAbstractItemView::NoSelection);
    importFileList_->setVisible(false);

    auto *bottomBar = new QHBoxLayout();

    importBackButton_ = new QPushButton("< Wstecz", card);
    importBackButton_->setCursor(Qt::PointingHandCursor);
    bottomBar->addWidget(importBackButton_);

    bottomBar->addStretch();

    importNextButton_ = new QPushButton("Dalej >", card);
    importNextButton_->setObjectName("PrimaryBtn");
    importNextButton_->setEnabled(false);
    importNextButton_->setCursor(Qt::PointingHandCursor);
    bottomBar->addWidget(importNextButton_);

    cardLayout->addWidget(titleLabel);
    cardLayout->addWidget(importProjectLabel_);
    cardLayout->addWidget(addFilesButton_);
    cardLayout->addWidget(importFileList_, 1);
    cardLayout->addStretch();
    cardLayout->addLayout(bottomBar);

    outerLayout->addWidget(card);
    stackedWidget_->addWidget(page); // Indeks 1

    connect(addFilesButton_, &QPushButton::clicked, this, &MainWindow::onWizardAddFilesClicked);
    connect(importBackButton_, &QPushButton::clicked, this, &MainWindow::onBackToWelcomeClicked);
    connect(importNextButton_, &QPushButton::clicked, this, &MainWindow::onNextToAnalysisClicked);
}

void MainWindow::setupAnalysisPage() {
    auto *page = new QWidget(this);
    auto *mainLayout = new QVBoxLayout(page);
    mainLayout->setContentsMargins(32, 32, 32, 32);
    mainLayout->setSpacing(20);

    auto *topBar = new QHBoxLayout();
    auto *titleLabel = new QLabel("Panel obróbki danych", page);
    titleLabel->setObjectName("Header");

    analysisStatusLabel_ = new QLabel(page);
    analysisStatusLabel_->setObjectName("SubHeader");

    auto *headerTextLayout = new QVBoxLayout();
    headerTextLayout->addWidget(titleLabel);
    headerTextLayout->addWidget(analysisStatusLabel_);

    changeProjectButton_ = new QPushButton("Zmień projekt", page);
    changeProjectButton_->setCursor(Qt::PointingHandCursor);

    addMoreDataButton_ = new QPushButton("+ Dodaj nowe dane", page);
    addMoreDataButton_->setCursor(Qt::PointingHandCursor);

    topBar->addLayout(headerTextLayout);
    topBar->addStretch();
    topBar->addWidget(changeProjectButton_);
    topBar->addWidget(addMoreDataButton_);

    auto *contentLayout = new QHBoxLayout();
    contentLayout->setSpacing(24);

    // Lewa kolumna: wczytane pliki
    auto *filesCard = new QFrame(page);
    filesCard->setObjectName("Card");
    filesCard->setFixedWidth(380);
    auto *filesLayout = new QVBoxLayout(filesCard);
    filesLayout->setContentsMargins(20, 20, 20, 20);

    auto *filesHeader = new QLabel("Wczytane pliki (.log):", filesCard);
    filesHeader->setStyleSheet("font-weight: bold; font-size: 16px; color: #ffffff;");
    analysisFileList_ = new QListWidget(filesCard);
    analysisFileList_->setSelectionMode(QAbstractItemView::NoSelection);

    filesLayout->addWidget(filesHeader);
    filesLayout->addWidget(analysisFileList_);

    // Prawa kolumna: funkcje analizy
    auto *toolsCard = new QFrame(page);
    toolsCard->setObjectName("Card");
    auto *toolsLayout = new QVBoxLayout(toolsCard);
    toolsLayout->setContentsMargins(24, 24, 24, 24);
    toolsLayout->setSpacing(16);

    auto *toolsHeader = new QLabel("Dostępne operacje analizy", toolsCard);
    toolsHeader->setStyleSheet("font-weight: bold; font-size: 18px; color: #ffffff;");

    quadCoincidenceButton_ = new QPushButton("Koincydencje poczwórne", toolsCard);
    quadCoincidenceButton_->setObjectName("PrimaryBtn");
    quadCoincidenceButton_->setFixedWidth(280);
    quadCoincidenceButton_->setCursor(Qt::PointingHandCursor);

    toolsLayout->addWidget(toolsHeader);
    toolsLayout->addWidget(quadCoincidenceButton_);
    toolsLayout->addStretch();

    contentLayout->addWidget(filesCard);
    contentLayout->addWidget(toolsCard, 1);

    mainLayout->addLayout(topBar);
    mainLayout->addLayout(contentLayout, 1);

    stackedWidget_->addWidget(page); // Indeks 2

    connect(changeProjectButton_, &QPushButton::clicked, this, &MainWindow::onBackToWelcomeClicked);
    connect(addMoreDataButton_, &QPushButton::clicked, this, &MainWindow::onDirectAddMoreDataClicked);
    connect(quadCoincidenceButton_, &QPushButton::clicked, this, &MainWindow::onQuadrupleCoincidenceClicked);
}

void MainWindow::onCreateProjectClicked() {
    QDialog dialog(this);
    dialog.setWindowTitle("Nowy projekt");
    dialog.setFixedWidth(440);
    dialog.setStyleSheet(this->styleSheet());

    auto *layout = new QVBoxLayout(&dialog);
    layout->setContentsMargins(24, 24, 24, 24);
    layout->setSpacing(16);

    auto *label = new QLabel("Podaj nazwę nowego projektu:", &dialog);
    label->setStyleSheet("font-size: 16px; font-weight: bold; color: #ffffff;");

    auto *nameEdit = new QLineEdit(&dialog);
    nameEdit->setPlaceholderText("np. Pomiar_Mionow_01");

    auto *btnLayout = new QHBoxLayout();
    btnLayout->addStretch();

    auto *cancelBtn = new QPushButton("Anuluj", &dialog);
    auto *createBtn = new QPushButton("Utwórz", &dialog);
    createBtn->setObjectName("PrimaryBtn");
    createBtn->setDefault(true);

    btnLayout->addWidget(cancelBtn);
    btnLayout->addWidget(createBtn);

    layout->addWidget(label);
    layout->addWidget(nameEdit);
    layout->addLayout(btnLayout);

    connect(cancelBtn, &QPushButton::clicked, &dialog, &QDialog::reject);
    connect(createBtn, &QPushButton::clicked, &dialog, [&]() {
        QString rawName = nameEdit->text().trimmed();
        if (rawName.isEmpty() || rawName == "." || rawName == "..") {
            QMessageBox::warning(&dialog, "Nieprawidłowa nazwa", "Wpisz poprawną nazwę projektu.");
            return;
        }

        // Sprawdzenie niedozwolonych znaków w nazwach folderów (Windows / Linux)
        static const QRegularExpression invalidChars(R"([<>:"/\\|?*])");
        if (rawName.contains(invalidChars)) {
            QMessageBox::warning(
                &dialog,
                "Nieprawidłowa nazwa",
                "Nazwa projektu nie może zawierać znaków: < > : \" / \\ | ? *"
            );
            return;
        }

        fs::path newProjectPath = projectsRootDir_ / toFsPath(rawName);
        std::error_code ec;
        if (fs::exists(newProjectPath, ec)) {
            QMessageBox::warning(&dialog, "Projekt już istnieje", "Projekt o tej nazwie już istnieje.");
            return;
        }

        if (!fs::create_directories(newProjectPath, ec) || ec) {
            QMessageBox::critical(&dialog, "Błąd", "Nie udało się utworzyć folderu projektu.");
            return;
        }

        dialog.accept();
    });

    if (dialog.exec() == QDialog::Accepted) {
        refreshProjectList(nameEdit->text().trimmed());
    }
}

void MainWindow::onProjectSelectionChanged() {
    auto selectedItems = projectList_->selectedItems();
    welcomeNextButton_->setEnabled(!selectedItems.isEmpty());
}

void MainWindow::onNextFromWelcomeClicked() {
    auto selectedItems = projectList_->selectedItems();
    if (selectedItems.isEmpty()) {
        return;
    }

    QString projectName = selectedItems.first()->data(Qt::UserRole).toString();
    currentProjectDir_ = projectsRootDir_ / toFsPath(projectName);

    refreshFileLists();

    // Jeśli projekt ma już dane -> pomiń ekran "Dodaj dane" i przejdź od razu do obróbki (indeks 2).
    // Jeśli to nowy projekt bez danych -> otwórz ekran "Dodaj dane" (indeks 1).
    if (!getSavedLogFiles().empty()) {
        stackedWidget_->setCurrentIndex(2);
    } else {
        stackedWidget_->setCurrentIndex(1);
    }
}

void MainWindow::onWizardAddFilesClicked() {
    if (importFilesIntoCurrentProject()) {
        refreshFileLists();
    }
}

void MainWindow::onBackToWelcomeClicked() {
    QString currentName = currentProjectDir_.empty()
        ? QString()
        : fromFsPath(currentProjectDir_.filename());
    refreshProjectList(currentName);
    stackedWidget_->setCurrentIndex(0);
}

void MainWindow::onNextToAnalysisClicked() {
    refreshFileLists();
    stackedWidget_->setCurrentIndex(2);
}

void MainWindow::onDirectAddMoreDataClicked() {
    // Bezpośrednio otwiera przeglądarkę plików bez powrotu do okna kreatora
    if (importFilesIntoCurrentProject()) {
        refreshFileLists();
    }
}

bool MainWindow::importFilesIntoCurrentProject() {
    if (currentProjectDir_.empty()) {
        return false;
    }

    QStringList selectedFiles = QFileDialog::getOpenFileNames(
        this,
        "Wybierz pliki z detektora",
        QString(),
        "Pliki pomiarowe (*.log);;Wszystkie pliki (*)"
    );

    if (selectedFiles.isEmpty()) {
        return false;
    }

    int copiedCount = 0;
    for (const QString &fileStr : selectedFiles) {
        fs::path srcPath = toFsPath(fileStr);
        fs::path destPath = currentProjectDir_ / srcPath.filename();

        std::error_code ec;
        fs::copy_file(srcPath, destPath, fs::copy_options::overwrite_existing, ec);
        if (!ec) {
            ++copiedCount;
        } else {
            QMessageBox::warning(
                this,
                "Błąd kopiowania",
                "Nie udało się zapisać pliku:\n" + fromFsPath(srcPath.filename())
            );
        }
    }

    return copiedCount > 0;
}

void MainWindow::onQuadrupleCoincidenceClicked() {
    QMessageBox::information(
        this,
        "Koincydencje poczwórne",
        "Funkcja 'Koincydencje poczwórne' jest na razie atrapą.\n"
        "W kolejnym kroku podepniemy tutaj Twój kod C++ / ROOT."
    );
}

void MainWindow::confirmAndDeleteProject(const fs::path &projectPath) {
    QString projectName = fromFsPath(projectPath.filename());

    QMessageBox msgBox(this);
    msgBox.setWindowTitle("Potwierdzenie usunięcia projektu");
    msgBox.setText(
        QString("Czy na pewno chcesz trwale usunąć cały projekt:\n„%1” wraz ze wszystkimi jego plikami?")
            .arg(projectName)
    );
    msgBox.setIcon(QMessageBox::Warning);

    QPushButton *yesBtn = msgBox.addButton("Tak, usuń", QMessageBox::YesRole);
    QPushButton *noBtn = msgBox.addButton("Anuluj", QMessageBox::NoRole);
    msgBox.setDefaultButton(noBtn);
    msgBox.exec();

    if (msgBox.clickedButton() != yesBtn) {
        return;
    }

    std::error_code ec;
    fs::remove_all(projectPath, ec);
    if (ec) {
        QMessageBox::critical(
            this,
            "Błąd usuwania",
            "Nie udało się trwale usunąć projektu:\n" + projectName
        );
        return;
    }

    if (currentProjectDir_ == projectPath) {
        currentProjectDir_.clear();
    }

    refreshProjectList();
}

void MainWindow::confirmAndDeleteFile(const fs::path &filePath) {
    QMessageBox msgBox(this);
    msgBox.setWindowTitle("Potwierdzenie usunięcia");
    msgBox.setText(
        QString("Czy na pewno chcesz trwale usunąć plik:\n%1?")
            .arg(fromFsPath(filePath.filename()))
    );
    msgBox.setIcon(QMessageBox::Warning);

    QPushButton *yesBtn = msgBox.addButton("Tak, usuń", QMessageBox::YesRole);
    QPushButton *noBtn = msgBox.addButton("Anuluj", QMessageBox::NoRole);
    msgBox.setDefaultButton(noBtn);
    msgBox.exec();

    if (msgBox.clickedButton() != yesBtn) {
        return;
    }

    std::error_code ec;
    bool removed = fs::remove(filePath, ec);
    if (!removed || ec) {
        QMessageBox::critical(
            this,
            "Błąd usuwania",
            "Nie udało się trwale usunąć pliku:\n" + fromFsPath(filePath.filename())
        );
        return;
    }

    refreshFileLists();
}

std::vector<fs::path> MainWindow::getProjectDirectories() const {
    std::vector<fs::path> dirs;
    std::error_code ec;

    if (!fs::exists(projectsRootDir_, ec)) {
        return dirs;
    }

    for (const auto &entry : fs::directory_iterator(projectsRootDir_, ec)) {
        if (entry.is_directory(ec)) {
            dirs.push_back(entry.path());
        }
    }

    std::sort(dirs.begin(), dirs.end());
    return dirs;
}

std::vector<fs::path> MainWindow::getSavedLogFiles() const {
    std::vector<fs::path> files;
    std::error_code ec;

    if (currentProjectDir_.empty() || !fs::exists(currentProjectDir_, ec)) {
        return files;
    }

    for (const auto &entry : fs::directory_iterator(currentProjectDir_, ec)) {
        if (entry.is_regular_file(ec)) {
            QString ext = fromFsPath(entry.path().extension()).toLower();
            if (ext == ".log") {
                files.push_back(entry.path());
            }
        }
    }

    std::sort(files.begin(), files.end());
    return files;
}

void MainWindow::refreshProjectList(const QString &projectToSelect) {
    auto projects = getProjectDirectories();
    projectList_->clear();

    QListWidgetItem *itemToSelect = nullptr;

    for (const auto &projectPath : projects) {
        QString name = fromFsPath(projectPath.filename());

        auto *item = new QListWidgetItem(projectList_);
        item->setData(Qt::UserRole, name);

        auto *rowWidget = new QWidget(projectList_);
        rowWidget->setObjectName("ListRow");

        auto *rowLayout = new QHBoxLayout(rowWidget);
        rowLayout->setContentsMargins(10, 4, 6, 4);
        rowLayout->setSpacing(8);

        auto *nameLabel = new QLabel(name, rowWidget);
        nameLabel->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);
        // Przepuszcza kliknięcia myszy do QListWidgetItem, aby zaznaczanie wiersza działało płynnie
        nameLabel->setAttribute(Qt::WA_TransparentForMouseEvents);

        auto *deleteBtn = new QPushButton("X", rowWidget);
        deleteBtn->setObjectName("DeleteBtn");
        deleteBtn->setFixedSize(26, 26);
        deleteBtn->setCursor(Qt::PointingHandCursor);
        deleteBtn->setToolTip("Trwale usuń projekt");

        rowLayout->addWidget(nameLabel);
        rowLayout->addWidget(deleteBtn);

        item->setSizeHint(QSize(rowWidget->sizeHint().width(), 38));
        projectList_->setItemWidget(item, rowWidget);

        if (!projectToSelect.isEmpty() && name == projectToSelect) {
            itemToSelect = item;
        }

        connect(deleteBtn, &QPushButton::clicked, this, [this, projectPath]() {
            QTimer::singleShot(0, this, [this, projectPath]() {
                confirmAndDeleteProject(projectPath);
            });
        });
    }

    projectList_->setVisible(!projects.empty());

    if (itemToSelect) {
        projectList_->setCurrentItem(itemToSelect);
    }

    onProjectSelectionChanged();
}

void MainWindow::populateFileListWidget(QListWidget *listWidget, const std::vector<fs::path> &files) {
    listWidget->clear();

    for (const auto &filePath : files) {
        auto *item = new QListWidgetItem(listWidget);

        auto *rowWidget = new QWidget(listWidget);
        rowWidget->setObjectName("ListRow");

        auto *rowLayout = new QHBoxLayout(rowWidget);
        rowLayout->setContentsMargins(10, 4, 6, 4);
        rowLayout->setSpacing(8);

        auto *nameLabel = new QLabel(fromFsPath(filePath.filename()), rowWidget);
        nameLabel->setSizePolicy(QSizePolicy::Expanding, QSizePolicy::Preferred);

        auto *deleteBtn = new QPushButton("X", rowWidget);
        deleteBtn->setObjectName("DeleteBtn");
        deleteBtn->setFixedSize(26, 26);
        deleteBtn->setCursor(Qt::PointingHandCursor);
        deleteBtn->setToolTip("Trwale usuń plik");

        rowLayout->addWidget(nameLabel);
        rowLayout->addWidget(deleteBtn);

        item->setSizeHint(QSize(rowWidget->sizeHint().width(), 36));
        listWidget->setItemWidget(item, rowWidget);

        connect(deleteBtn, &QPushButton::clicked, this, [this, filePath]() {
            QTimer::singleShot(0, this, [this, filePath]() {
                confirmAndDeleteFile(filePath);
            });
        });
    }
}

void MainWindow::refreshFileLists() {
    auto files = getSavedLogFiles();
    QString projectName = currentProjectDir_.empty()
        ? QString("Brak")
        : fromFsPath(currentProjectDir_.filename());

    populateFileListWidget(importFileList_, files);
    populateFileListWidget(analysisFileList_, files);

    bool hasFiles = !files.empty();
    importFileList_->setVisible(hasFiles);
    importNextButton_->setEnabled(hasFiles);

    importProjectLabel_->setText(
        QString("Projekt: %1 — wybierz jeden lub kilka plików pomiarowych (.log) z komputera.")
            .arg(projectName)
    );

    if (hasFiles) {
        addFilesButton_->setText("Dodaj kolejny plik");
    } else {
        addFilesButton_->setText("Dodaj pliki");
    }

    analysisStatusLabel_->setText(
        QString("Aktywny projekt: %1  |  Liczba załadowanych plików: %2")
            .arg(projectName)
            .arg(files.size())
    );
}