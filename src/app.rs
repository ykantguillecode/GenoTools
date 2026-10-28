use eframe::egui;
use std::path::PathBuf;

use crate::home::{self, HomeAction};
use crate::model::{SeqKind, Sequence};
use crate::seqview::{self, Document};
use crate::{formats, newseq, tabs, titlebar};

pub enum Tab {
    Home,
    NewSequence,
    Sequence(Document),
}

impl Tab {
    pub fn title(&self) -> String {
        match self {
            Tab::Home => "Home".to_owned(),
            Tab::NewSequence => "New Sequence".to_owned(),
            Tab::Sequence(d) => d.seq.name.clone(),
        }
    }
}

pub struct GeneRs {
    pub project_folder: Option<PathBuf>,
    pub recent_files: Vec<PathBuf>,
    pub recent_projects: Vec<PathBuf>,
    pub tabs: Vec<Tab>,
    pub active: usize,
    pub error: Option<String>,
}

impl Default for GeneRs {
    fn default() -> Self {
        Self {
            project_folder: None,
            recent_files: load_list("recent_files.txt"),
            recent_projects: load_list("recent_projects.txt"),
            tabs: vec![Tab::Home],
            active: 0,
            error: None,
        }
    }
}

impl GeneRs {
    pub fn open_sequence(&mut self, path: PathBuf) {
        match formats::read_path(&path) {
            Ok(seqs) => {
                self.error = None;
                self.recent_files.retain(|p| p != &path);
                self.recent_files.insert(0, path.clone());
                self.recent_files.truncate(10);
                save_list("recent_files.txt", &self.recent_files);

                for s in seqs {
                    self.tabs.push(Tab::Sequence(Document::new(s)));
                }
                self.active = self.tabs.len() - 1;
            }
            Err(e) => {
                self.error = Some(format!("{}: {e}", home::file_name(&path)));
            }
        }
    }

    pub fn open_project(&mut self, path: PathBuf) {
        self.recent_projects.retain(|p| p != &path);
        self.recent_projects.insert(0, path.clone());
        self.recent_projects.truncate(10);
        save_list("recent_projects.txt", &self.recent_projects);
        self.project_folder = Some(path);
    }

    fn open_new_tab(&mut self) {
        if let Some(i) = self.tabs.iter().position(|t| matches!(t, Tab::NewSequence)) {
            self.active = i;
        } else {
            self.tabs.push(Tab::NewSequence);
            self.active = self.tabs.len() - 1;
        }
    }

    fn close_tab(&mut self, i: usize) {
        if i == 0 || i >= self.tabs.len() {
            return;
        }
        self.tabs.remove(i);
        if i < self.active || self.active >= self.tabs.len() {
            self.active = self.active.saturating_sub(1);
        }
    }

    fn create_sequence(&mut self, kind: SeqKind) {
        self.tabs[self.active] = Tab::Sequence(Document::new(Sequence::new_empty(kind)));
    }
}

impl eframe::App for GeneRs {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        titlebar::show(ui, "gene-rs");

        let mut action = HomeAction::None;
        let mut dismiss_error = false;

        egui::Panel::left("project_panel")
            .default_size(220.0)
            .show(ui, |ui| home::project_panel(ui, self, &mut action));

        egui::CentralPanel::default().show(ui, |ui| {
            tabs::show(ui, self, &mut action);
            home::toolbar(ui, &mut action);

            if let Some(err) = &self.error {
                ui.horizontal(|ui| {
                    ui.colored_label(egui::Color32::LIGHT_RED, err);
                    if ui.small_button("×").clicked() {
                        dismiss_error = true;
                    }
                });
            }

            let idx = self.active;
            if matches!(self.tabs[idx], Tab::Home) {
                home::content(ui, self, &mut action);
            } else if matches!(self.tabs[idx], Tab::NewSequence) {
                newseq::show(ui, &mut action);
            } else if let Tab::Sequence(doc) = &mut self.tabs[idx] {
                seqview::show(ui, doc);
            }
        });

        if dismiss_error {
            self.error = None;
        }

        match action {
            HomeAction::OpenFolder => {
                if let Some(p) = rfd::FileDialog::new().pick_folder() {
                    self.open_project(p);
                }
            }
            HomeAction::OpenFile => {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter(
                        "Secuencias",
                        &["fa", "fasta", "fna", "faa", "fas", "gb", "gbk", "genbank", "gbff"],
                    )
                    .pick_file()
                {
                    self.open_sequence(p);
                }
            }
            HomeAction::OpenRecentFile(p) => self.open_sequence(p),
            HomeAction::OpenRecentProject(p) => self.open_project(p),
            HomeAction::NewSequence => self.open_new_tab(),
            HomeAction::CreateSequence(kind) => self.create_sequence(kind),
            HomeAction::SelectTab(i) => self.active = i,
            HomeAction::CloseTab(i) => self.close_tab(i),
            HomeAction::Import => { /* TODO */ }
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