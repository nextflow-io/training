export const sidebar = [
  "index",
  {
    "label": "Users",
    "translations": {
      "ca": "Usuaris",
      "de": "Nutzer*innen",
      "es": "Usuarios",
      "fr": "Utilisateur·rice·s",
      "hi": "उपयोगकर्ता",
      "it": "Utenti",
      "ko": "사용자",
      "pl": "Użytkownicy",
      "pt": "Usuários",
      "tr": "Kullanıcılar"
    },
    "items": [
      {
        "label": "Nextflow Run",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "nextflow_run"
          },
          "nextflow_run/00_orientation",
          "nextflow_run/01_run_nextflow",
          "nextflow_run/02_configure_pipeline",
          "nextflow_run/03_manage_executions",
          "nextflow_run/04_remote_repositories",
          "nextflow_run/next_steps"
        ]
      },
      {
        "label": "Use nf-core",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "nfcore_use"
          },
          "nfcore_use/00_orientation",
          "nfcore_use/01_run_demo",
          "nfcore_use/02_configure_execution",
          "nfcore_use/03_run_production_pipeline",
          "nfcore_use/04_custom_inputs",
          "nfcore_use/05_choose_pipeline",
          "nfcore_use/next_steps"
        ]
      },
      {
        "label": "Scale with Seqera",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "seqera_scale"
          },
          "seqera_scale/00_orientation",
          "seqera_scale/01_run_with_seqera",
          "seqera_scale/02_launch_from_cli",
          "seqera_scale/next_steps"
        ]
      },
      {
        "label": "Configure Execution",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "config_exec"
          },
          "config_exec/00_orientation",
          "config_exec/01_packaging_and_execution",
          "config_exec/02_resources_and_retries",
          "config_exec/03_profiles",
          "config_exec/next_steps"
        ]
      }
    ]
  },
  {
    "label": "Developers",
    "translations": {
      "ca": "Desenvolupadors",
      "de": "Entwickler*innen",
      "es": "Desarrolladores",
      "fr": "Développeur·euse·s",
      "hi": "डेवलपर्स",
      "it": "Sviluppatori",
      "ko": "개발자",
      "pl": "Programiści",
      "pt": "Desenvolvedores",
      "tr": "Geliştiriciler"
    },
    "items": [
      {
        "label": "Hello Nextflow",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "hello_nextflow"
          },
          "hello_nextflow/00_orientation",
          "hello_nextflow/01_hello_world",
          "hello_nextflow/02_hello_channels",
          "hello_nextflow/03_hello_workflow",
          "hello_nextflow/04_hello_containers",
          "hello_nextflow/05_hello_modules",
          "hello_nextflow/next_steps",
          "hello_nextflow/challenges"
        ]
      },
      {
        "label": "Build with nf-core",
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "nfcore_build"
          },
          "nfcore_build/00_orientation",
          "nfcore_build/01_rewrite_hello",
          "nfcore_build/02_use_module",
          "nfcore_build/03_make_module",
          "nfcore_build/04_input_validation",
          "nfcore_build/next_steps"
        ]
      },
      {
        "label": "Side Quests",
        "translations": {
          "hi": "साइड क्वेस्ट",
          "it": "Missioni Secondarie",
          "ko": "사이드 퀘스트",
          "pt": "Missões Secundárias",
          "tr": "Yan Görevler"
        },
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "side_quests"
          },
          "side_quests/orientation",
          {
            "label": "Developer Tools & Tricks",
            "translations": {
              "ca": "Eines i Trucs per a Desenvolupadors",
              "de": "Entwickler-Tools & Tricks",
              "es": "Herramientas y Trucos para Desarrolladores",
              "fr": "Outils et Astuces pour Développeurs",
              "hi": "डेवलपर टूल्स और ट्रिक्स",
              "it": "Strumenti e Trucchi per Sviluppatori",
              "ko": "개발자 도구 및 팁",
              "pl": "Narzędzia i Triki dla Programistów",
              "pt": "Ferramentas e Truques para Desenvolvedores",
              "tr": "Geliştirici Araçları ve İpuçları"
            },
            "items": [
              "side_quests/dev_environment",
              "side_quests/debugging",
              {
                "label": "Essential Scripting Patterns",
                "translations": {
                  "ca": "Patrons Essencials de Scripting",
                  "de": "Wesentliche Scripting-Muster",
                  "es": "Patrones Esenciales de Scripting",
                  "fr": "Modèles de Scripting Essentiels",
                  "hi": "आवश्यक स्क्रिप्टिंग पैटर्न",
                  "it": "Pattern Essenziali di Scripting",
                  "ko": "필수 스크립팅 패턴",
                  "pl": "Podstawowe Wzorce Skryptowania",
                  "pt": "Padrões Essenciais de Scripting",
                  "tr": "Temel Betik Kalıpları"
                },
                "collapsed": true,
                "items": [
                  "side_quests/essential_scripting_patterns",
                  "side_quests/essential_scripting_patterns/01_dataflow_vs_scripting",
                  "side_quests/essential_scripting_patterns/02_strings_and_functions",
                  "side_quests/essential_scripting_patterns/03_adaptive_processes",
                  "side_quests/essential_scripting_patterns/04_robust_workflows",
                  "side_quests/essential_scripting_patterns/summary",
                  {
                    "label": "Challenges",
                    "slug": "side_quests/essential_scripting_patterns/essential_scripting_patterns_challenges"
                  }
                ]
              }
            ]
          },
          {
            "label": "Deep Dives into Dataflow",
            "translations": {
              "ca": "Immersió en el Flux de Dades",
              "de": "Vertiefung in den Datenfluss",
              "es": "Inmersión en el Flujo de Datos",
              "fr": "Plongée dans le Flux de Données",
              "hi": "डेटाफ्लो में गहराई से जानकारी",
              "it": "Approfondimenti sul Flusso di Dati",
              "ko": "데이터 흐름 심층 분석",
              "pl": "Głębokie Zanurzenie w Przepływ Danych",
              "pt": "Aprofundando no Fluxo de Dados",
              "tr": "Veri Akışına Derinlemesine Bakış"
            },
            "items": [
              {
                "label": "File Input Processing",
                "translations": {
                  "ca": "Processament de fitxers d'entrada",
                  "de": "Verarbeitung von Datei-Eingaben",
                  "es": "Procesamiento de archivos de entrada",
                  "fr": "Traitement des fichiers en entrée",
                  "hi": "फ़ाइल इनपुट प्रोसेसिंग",
                  "it": "Elaborazione dell'input di file",
                  "ko": "파일 입력 처리",
                  "pl": "Przetwarzanie plików wejściowych",
                  "pt": "Processamento de Entrada de Arquivos",
                  "tr": "Dosya Girdi İşleme"
                },
                "collapsed": true,
                "items": [
                  "side_quests/working_with_files",
                  "side_quests/working_with_files/01_one_file",
                  "side_quests/working_with_files/02_many_files",
                  "side_quests/working_with_files/03_files_through_a_process",
                  "side_quests/working_with_files/summary",
                  {
                    "label": "Challenges",
                    "slug": "side_quests/working_with_files/working_with_files_challenges"
                  }
                ]
              },
              "side_quests/metadata",
              {
                "label": "Splitting and Grouping",
                "translations": {
                  "ca": "Divisió i Agrupació",
                  "de": "Aufteilen und Gruppieren",
                  "es": "División y Agrupación",
                  "fr": "Séparation et regroupement",
                  "hi": "विभाजन और समूहीकरण",
                  "it": "Suddivisione e Raggruppamento",
                  "ko": "분할 및 그룹화",
                  "pl": "Podział i grupowanie",
                  "pt": "Divisão e Agrupamento",
                  "tr": "Bölme ve Gruplama"
                },
                "collapsed": true,
                "items": [
                  "side_quests/splitting_and_grouping",
                  "side_quests/splitting_and_grouping/01_set_up_the_comparison",
                  "side_quests/splitting_and_grouping/02_run_in_parallel",
                  "side_quests/splitting_and_grouping/03_gather_and_report",
                  "side_quests/splitting_and_grouping/04_repeat_measurements",
                  "side_quests/splitting_and_grouping/summary",
                  {
                    "label": "Challenges",
                    "slug": "side_quests/splitting_and_grouping/splitting_and_grouping_challenges"
                  }
                ]
              }
            ]
          },
          {
            "label": "Modular Architecture in Action",
            "translations": {
              "ca": "Arquitectura Modular en Acció",
              "de": "Modulare Architektur in Aktion",
              "es": "Arquitectura Modular en Acción",
              "fr": "L'Architecture Modulaire en Action",
              "hi": "क्रियान्वित मॉड्यूलर आर्किटेक्चर",
              "it": "Architettura Modulare in Azione",
              "ko": "실전 모듈형 아키텍처",
              "pl": "Architektura Modularna w Praktyce",
              "pt": "Arquitetura Modular em Ação",
              "tr": "Modüler Mimari Uygulamada"
            },
            "items": [
              "side_quests/workflows_of_workflows"
            ]
          },
          {
            "label": "The Nextflow Extended Universe",
            "translations": {
              "ca": "L'Univers Estès de Nextflow",
              "de": "Das erweiterte Nextflow-Universum",
              "es": "El Universo Extendido de Nextflow",
              "fr": "L'Univers Étendu de Nextflow",
              "hi": "Nextflow का विस्तारित ब्रह्मांड",
              "it": "L'Universo Esteso di Nextflow",
              "ko": "Nextflow 확장 유니버스",
              "pl": "Rozszerzone Uniwersum Nextflow",
              "pt": "O Universo Estendido do Nextflow",
              "tr": "Nextflow'un Genişletilmiş Evreni"
            },
            "items": [
              "side_quests/nf_test",
              {
                "label": "Plugin Development",
                "translations": {
                  "ca": "Desenvolupament de Plugins",
                  "de": "Plugin-Entwicklung",
                  "es": "Desarrollo de Plugins",
                  "fr": "Développement de plugins",
                  "it": "Sviluppo di Plugin",
                  "ko": "플러그인 개발",
                  "pl": "Tworzenie wtyczek",
                  "pt": "Desenvolvimento de Plugins",
                  "tr": "Plugin Geliştirme"
                },
                "collapsed": true,
                "items": [
                  "side_quests/plugin_development",
                  "side_quests/plugin_development/01_plugin_basics",
                  "side_quests/plugin_development/02_create_project",
                  "side_quests/plugin_development/03_custom_functions",
                  "side_quests/plugin_development/04_build_and_test",
                  "side_quests/plugin_development/05_observers",
                  "side_quests/plugin_development/06_configuration",
                  "side_quests/plugin_development/summary",
                  "side_quests/plugin_development/next_steps"
                ]
              }
            ]
          }
        ]
      },
      {
        "label": "Nextflow for Science",
        "translations": {
          "ca": "Nextflow per a la Ciència",
          "de": "Nextflow für die Wissenschaft",
          "es": "Nextflow para Ciencia",
          "fr": "Nextflow pour la Science",
          "hi": "विज्ञान के लिए Nextflow",
          "it": "Nextflow per la Scienza",
          "ko": "과학을 위한 Nextflow",
          "pl": "Nextflow dla Nauki",
          "pt": "Nextflow para Ciência",
          "tr": "Bilim için Nextflow"
        },
        "collapsed": true,
        "items": [
          {
            "label": "Overview",
            "translations": {
              "ca": "Visió general",
              "de": "Überblick",
              "es": "Resumen",
              "fr": "Aperçu",
              "hi": "अवलोकन",
              "it": "Panoramica",
              "ko": "개요",
              "pl": "Przegląd",
              "pt": "Visão Geral",
              "tr": "Genel Bakış"
            },
            "slug": "nf4_science"
          },
          {
            "label": "Genomics",
            "translations": {
              "ca": "Genòmica",
              "es": "Genómica",
              "fr": "Génomique",
              "hi": "जीनोमिक्स",
              "it": "Genomica",
              "ko": "유전체학",
              "pl": "Genomika",
              "pt": "Genômica",
              "tr": "Genomik"
            },
            "collapsed": true,
            "items": [
              {
                "label": "Overview",
                "translations": {
                  "ca": "Visió general",
                  "de": "Überblick",
                  "es": "Resumen",
                  "fr": "Aperçu",
                  "hi": "अवलोकन",
                  "it": "Panoramica",
                  "ko": "개요",
                  "pl": "Przegląd",
                  "pt": "Visão Geral",
                  "tr": "Genel Bakış"
                },
                "slug": "nf4_science/genomics"
              },
              "nf4_science/genomics/00_orientation",
              "nf4_science/genomics/01_method",
              "nf4_science/genomics/02_per_sample_variant_calling",
              "nf4_science/genomics/03_joint_calling",
              "nf4_science/genomics/next_steps"
            ]
          },
          {
            "label": "RNAseq",
            "translations": {
              "fr": "ARNseq"
            },
            "collapsed": true,
            "items": [
              {
                "label": "Overview",
                "translations": {
                  "ca": "Visió general",
                  "de": "Überblick",
                  "es": "Resumen",
                  "fr": "Aperçu",
                  "hi": "अवलोकन",
                  "it": "Panoramica",
                  "ko": "개요",
                  "pl": "Przegląd",
                  "pt": "Visão Geral",
                  "tr": "Genel Bakış"
                },
                "slug": "nf4_science/rnaseq"
              },
              "nf4_science/rnaseq/00_orientation",
              "nf4_science/rnaseq/01_method",
              "nf4_science/rnaseq/02_single-sample",
              "nf4_science/rnaseq/03_multi-sample",
              "nf4_science/rnaseq/next_steps"
            ]
          },
          {
            "label": "Imaging",
            "translations": {
              "de": "Bildgebung",
              "fr": "Imagerie",
              "hi": "इमेजिंग",
              "ko": "이미징",
              "pl": "Obrazowanie",
              "pt": "Imagens",
              "tr": "Görüntüleme"
            },
            "collapsed": true,
            "items": [
              {
                "label": "Overview",
                "translations": {
                  "ca": "Visió general",
                  "de": "Überblick",
                  "es": "Resumen",
                  "fr": "Aperçu",
                  "hi": "अवलोकन",
                  "it": "Panoramica",
                  "ko": "개요",
                  "pl": "Przegląd",
                  "pt": "Visão Geral",
                  "tr": "Genel Bakış"
                },
                "slug": "nf4_science/imaging"
              },
              "nf4_science/imaging/00_orientation",
              "nf4_science/imaging/01_basics",
              "nf4_science/imaging/02_run_molkart",
              "nf4_science/imaging/03_inputs",
              "nf4_science/imaging/04_config",
              "nf4_science/imaging/next_steps"
            ]
          }
        ]
      }
    ]
  },
  {
    "label": "Setup & Help",
    "translations": {
      "ca": "Configuració i Ajuda",
      "de": "Einrichtung & Hilfe",
      "es": "Configuración y Ayuda",
      "fr": "Configuration et Aide",
      "hi": "सेटअप और सहायता",
      "it": "Configurazione e Aiuto",
      "ko": "설정 및 도움말",
      "pl": "Konfiguracja i Pomoc",
      "pt": "Configuração e Ajuda",
      "tr": "Kurulum ve Yardım"
    },
    "items": [
      {
        "label": "Training Environment",
        "translations": {
          "ca": "Entorn de Formació",
          "de": "Schulungsumgebung",
          "es": "Entorno de Capacitación",
          "fr": "Environnement de Formation",
          "hi": "प्रशिक्षण वातावरण",
          "it": "Ambiente di Formazione",
          "ko": "교육 환경",
          "pl": "Środowisko Szkoleniowe",
          "pt": "Ambiente de Treinamento",
          "tr": "Eğitim Ortamı"
        },
        "collapsed": true,
        "items": [
          "envsetup",
          "envsetup/01_setup",
          "envsetup/03_devcontainer",
          "envsetup/02_local"
        ]
      },
      "info/nxf_versions",
      "info/hello_pipeline",
      "help",
      "training_events",
      "contributing"
    ]
  }
];
