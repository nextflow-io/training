// Courses shown on the homepage, in the course picker and in My courses.
// Titles, parts and durations come from the pages themselves (`duration:` frontmatter on each
// numbered lesson); this file only holds what the pages can't say.
//
// To add a course: add its pages to sidebar.mjs, then add an entry here.
// `id` is the course folder (its overview page's slug). The order here is the order learners see.
// `icon` is a name from src/icons.mjs. `buildsOn` lists the courses to take first (empty: a good first course).
// `intro` makes a course the homepage's "Start here" course for its group, with this as its text.
// `short` replaces `blurb` on the homepage, where the blurb is too long.

export const groups = {
  run: 'Run pipelines',
  write: 'Write pipelines',
  science: 'Nextflow for Science',
};

export const courses = [
  {
    id: 'nextflow_run',
    buildsOn: [],
    group: 'run',
    icon: 'play',
    blurb: 'Launch pipelines, find outputs, use containers.',
    intro:
      'Run existing pipelines without writing any code. Launch a pipeline, find its outputs, use containers and change basic settings.',
    level: 'Beginner',
    next: ['nfcore_use', 'config_exec'],
  },
  {
    id: 'hello_nextflow',
    buildsOn: [],
    group: 'write',
    icon: 'code',
    blurb: 'Processes, channels, modules, containers and config.',
    intro:
      'Write your own pipeline from scratch, one part at a time: processes, channels, modules, containers and configuration.',
    level: 'Beginner',
    next: ['nfcore_build', 'side_quests'],
  },
  {
    id: 'config_exec',
    buildsOn: ['nextflow_run'],
    group: 'run',
    icon: 'sliders',
    blurb: 'Resources, retries and execution profiles.',
    level: 'Intermediate',
    next: ['nfcore_use', 'seqera_scale'],
  },
  {
    id: 'nfcore_use',
    buildsOn: ['nextflow_run'],
    group: 'run',
    icon: 'package',
    blurb: 'Find, run and configure community pipelines.',
    level: 'Beginner',
    next: ['seqera_scale', 'nfcore_build'],
  },
  {
    id: 'nfcore_build',
    buildsOn: ['hello_nextflow', 'nfcore_use'],
    group: 'write',
    icon: 'hammer',
    blurb: 'Template, modules and input validation.',
    level: 'Intermediate',
    next: ['side_quests'],
  },
  {
    id: 'seqera_scale',
    buildsOn: ['nextflow_run', 'nfcore_use'],
    group: 'run',
    icon: 'cloud',
    blurb: 'Launch and monitor runs in Seqera Platform.',
    level: 'Intermediate',
    next: ['config_exec'],
  },
  {
    id: 'nf4_science/genomics',
    buildsOn: ['hello_nextflow'],
    group: 'science',
    icon: 'dna',
    blurb: 'Develop a variant calling pipeline, from per-sample calls to joint calling on a cohort.',
    short: 'Develop a variant calling pipeline.',
    level: 'Intermediate',
    next: ['side_quests', 'nfcore_build'],
  },
  {
    id: 'nf4_science/rnaseq',
    buildsOn: ['hello_nextflow'],
    group: 'science',
    icon: 'chart',
    blurb: 'Develop a bulk RNAseq processing pipeline, from a single sample to multi-sample paired-end data.',
    short: 'Develop a bulk RNAseq pipeline.',
    level: 'Intermediate',
    next: ['side_quests', 'nfcore_build'],
  },
  {
    id: 'nf4_science/imaging',
    buildsOn: [],
    group: 'science',
    icon: 'image',
    blurb: 'Run and configure imaging pipelines, using nf-core/molkart as the worked example.',
    short: 'Run and configure nf-core/molkart.',
    level: 'Intermediate',
    next: ['nfcore_use', 'config_exec'],
  },
];

// Each Side Quest in the "Side Quests" group of sidebar.mjs is a course of its own; this is the group's landing page.
export const sideQuests = { id: 'side_quests', group: 'write', icon: 'compass' };

// Shown on course overview pages. Keep in step with courseInfo.defaultTechnicalRequirements.
export const nextflowVersion = '25.10.2';
