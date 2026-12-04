---
title: The Hello pipeline
description: Recap of what the Hello pipeline does and how it is structured.
hide:
  - toc
  - footer
---

# The Hello pipeline

Most of our training courses use a simple domain-agnostic pipeline to demonstrate Nextflow concepts and mechanisms.
The Hello Nextflow course shows how to develop this pipeline in a step-by step way that explains every design and implementation decision.
Other trainings use this pipeline, or parts of it, as a starting point.

This page summarizes the state of the pipeline as it stands at the completion of the Hello Nextflow course.

### Summary description

The Hello workflow takes a CSV file of names, writes a greeting for each name to its own file, translates each greeting into another language, collects the translated greetings into a single file, and outputs a text file containing an ASCII picture of a fun character saying the greetings.

### Workflow steps (processes)

The four steps are implemented as Nextflow processes (`sayHello`, `translateGreeting`, `collectGreetings`, and `cowpy`) stored in separate module files.

1. **`sayHello`:** Writes a greeting for each name to its own file (e.g., "Hello, Mateo!" in `Mateo.txt`)
2. **`translateGreeting`:** Translates each greeting into the language set by `--language` (default `es`, e.g., "Hola, Mateo!" in `es-Mateo.txt`)
3. **`collectGreetings`:** Collects all the translated greetings into a single file, named after the batch and the language, and writes a report with the number of greetings
4. **`cowpy`:** Generates ASCII art of the collected greetings using the `cowpy` tool

### Diagram

<figure class="drawio">
--8<-- "docs/en/docs/hello_nextflow/img/hello-pipeline-complete.drawio.svg"
</figure>

### Results

The results are published to a directory called `results/`, under a subdirectory named after the batch.
The final output of the pipeline, run on `data/names.csv` with the default parameters, is a plain text file containing ASCII art of a turkey saying the translated greetings:

```bash
nextflow run main.nf --input data/names.csv
```

```txt title="results/batch/cowpy-batch-es-greetings.txt"
 ________________
/ Hola, Raphael! \
| Hola, Celine!  |
\ Hola, Mateo!   /
 ----------------
  \                                  ,+*^^*+___+++_
   \                           ,*^^^^              )
    \                       _+*                     ^**+_
     \                    +^       _ _++*+_+++_,         )
              _+^^*+_    (     ,+*^ ^          \+_        )
             {       )  (    ,(    ,_+--+--,      ^)      ^\
            { (\@)    } f   ,(  ,+-^ __*_*_  ^^\_   ^\       )
           {:;-/    (_+*-+^^^^^+*+*<_ _++_)_    )    )      /
          ( /  (    (        ,___    ^*+_+* )   <    <      \
           U _/     )    *--<  ) ^\-----++__)   )    )       )
            (      )  _(^)^^))  )  )\^^^^^))^*+/    /       /
          (      /  (_))_^)) )  )  ))^^^^^))^^^)__/     +^^
         (     ,/    (^))^))  )  ) ))^^^^^^^))^^)       _)
          *+__+*       (_))^)  ) ) ))^^^^^^))^^^^^)____*^
          \             \_)^)_)) ))^^^^^^^^^^))^^^^)
           (_             ^\__^^^^^^^^^^^^))^^^^^^^)
             ^\___            ^\__^^^^^^))^^^^^^^^)\\
                  ^^^^^\uuu/^^\uuu/^^^^\^\^\^\^\^\^\^\
                     ___) >____) >___   ^\_\_\_\_\_\_\)
                    ^^^//\\_^^//\\_^       ^(\_\_\_\)
                      ^^^ ^^ ^^^ ^
```

You may encounter some variations in the specifics depending on the course the pipeline is featured in.
