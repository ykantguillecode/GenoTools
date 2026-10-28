use eframe::egui;
use std::path::PathBuf;

use crate::home::{self, HomeAction};

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub open_file: Option<PathBuf>, // placeholder hasta tener el visor
}

impl Default for GeneRs {
    fn default() -> Self {
        Self {
            project_folder: None,
            recent_files: load_list("recent_files.txt"),
            recent_projects: load_list("recent_projects.txt"),
            open_file: None,
        }
    }
}

impl GeneRs {
    pub fn open_sequence(&mut self, path: PathBuf) {
        self.recent_files.retain(|p| p != &path);
        self.recent_files.insert(0, path.clone());
        self.recent_files.truncate(10);
        save_list("recent_files.txt", &self.recent_files);
        self.open_file = Some(path);
    }

    pub fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|p| p != &path);
        self.recent_projects.insert(0, path.clone());
        self.recent_projects.truncate(10);
        save_list("recent_projects.txt", &self.recent_projects);
        self.project_folder = Some(path);
    }
}

impl eframe::App for GeneRs {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let mut action = HomeAction::None;

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .show(ui, |ui| home::project_panel(ui, self, &mut action));

        egui::CentralPanel::default().show(ui, |ui| {
            home::central(ui, self, &mut action);
        });

        match action {
            HomeAction::OpenFolder => {
                if let Some(p) = rfd::FileDialog::new().pick_folder() {
                    self.open_project(p);
                }
            }
            HomeAction::OpenFile => {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("Secuencias", &["gb", "gbk", "fasta", "fa", "dna"])
                    .pick_file()
                {
                    self.open_sequence(p);
                }
            }
            HomeAction::OpenRecentFile(p) => self.open_sequence(p),
            HomeAction::OpenRecentProject(p) => self.open_project(p),
            HomeAction::NewSequence => { /* TODO: editor vacío */ }
            HomeAction::Import => { /* TODO: importadores */ }
            HomeAction::None => {}
        }
    }
}

fn config_path(name: &str) -> Option<PathBuf> {
    let dir = dirs::config_dir()?.join("gene-rs");
    std::fs::create_dir_all(&dir).ok()?;
    Some(dir.join(name))
}

fn load_list(name: &str) -> Vec<PathBuf> {
    config_path(name)
        .and_then(|p| std::fs::read_to_string(p).ok())
        .map(|s| s.lines().map(PathBuf::from).collect())
        .unwrap_or_default()
}

fn save_list(name: &str, list: &[PathBuf]) {
    if let Some(p) = config_path(name) {
        let text: Vec<String> = list.iter().map(|p| p.display().to_string()).collect();
        let _ = std::fs::write(p, text.join("\n"));
    }
}