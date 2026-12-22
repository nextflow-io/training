import { defineCollection } from 'astro:content';
import { glob } from 'astro/loaders';
import { z } from 'astro/zod';
import { docsLoader, i18nLoader } from '@astrojs/starlight/loaders';
import { docsSchema, i18nSchema } from '@astrojs/starlight/schema';
import { translatedLocales, translations } from './locales.mjs';

// docsLoader() takes no pattern, so English-only builds use its glob with the language folders left out.
const englishLoader = glob({
  base: './src/content/docs',
  pattern: ['**/[^_]*.{md,mdx}', `!{${translatedLocales.join(',')}}/**`],
});

const additionalInformation = z
  .object({
    technical_requirements: z.union([z.literal(true), z.string()]).optional(),
    learning_objectives: z.array(z.string()).optional(),
    audience_prerequisites: z.array(z.string()).optional(),
    videos: z.string().optional(),
    videos_playlist: z.string().url().optional(),
  })
  .refine((v) => !(v.videos && v.videos_playlist), 'videos and videos_playlist are mutually exclusive');

export const collections = {
  docs: defineCollection({
    loader: translations ? docsLoader() : englishLoader,
    schema: docsSchema({
      extend: z.object({
        // Minutes. On each numbered lesson page, and on a one-page Side Quest's page.
        duration: z.number().int().positive().optional(),
        // On a Side Quest's first page: Side Quests to take first. The homepage plan warns when they are missing.
        builds_on: z.array(z.string()).optional(),
        page_type: z.literal('index_page').optional(),
        index_type: z.enum(['course', 'module']).optional(),
        additional_information: additionalInformation.optional(),
        // The lesson video, shown in the right sidebar
        video: z
          .string()
          .regex(/^[\w-]{11}$/, 'video must be a YouTube video ID (11 characters, as in watch?v=...)')
          .optional(),
        video_playlist: z
          .string()
          .regex(/^PL[\w-]{16,32}$/, 'video_playlist must be a YouTube playlist ID (PL..., as in playlist?list=...)')
          .optional(),
        // A docs page id, checked when the page renders
        video_transcript: z.string().optional(),
      }),
    }),
  }),
  i18n: defineCollection({
    loader: i18nLoader(),
    schema: i18nSchema({
      extend: z
        .object({
          'courseInfo.courseSummary': z.string(),
          'courseInfo.additionalInformation': z.string(),
          'courseInfo.technicalRequirements': z.string(),
          'courseInfo.learningObjectives': z.string(),
          'courseInfo.audiencePrerequisites': z.string(),
          'courseInfo.courseVideos': z.string(),
          'courseInfo.defaultTechnicalRequirements': z.string(),
          'courseInfo.defaultVideos': z.string(),
          'courseInfo.viewPlaylist': z.string(),
          'consent.title': z.string(),
          'consent.description': z.string(),
          'consent.posthog': z.string(),
        })
        .partial()
        // Redesign UI strings (`nf.*`). English is the fallback for other languages.
        .catchall(z.string()),
    }),
  }),
};
