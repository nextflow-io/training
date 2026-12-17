// The word lists Nextflow names its runs from (nextflow/util/NameGenerator.groovy, Apache 2.0).
const ADJECTIVES = `
admiring adoring agitated amazing angry astonishing awesome backstabbing berserk big boring chaotic cheeky
cheesy clever compassionate condescending confident cranky crazy curious deadly desperate determined
distracted distraught disturbed dreamy drunk ecstatic elated elegant evil exotic extravagant fabulous fervent
festering focused friendly furious gigantic gloomy golden goofy grave happy high hopeful hungry infallible
insane intergalactic irreverent jolly jovial kickass lethal lonely loving loquacious mad magical maniac
marvelous mighty modest nasty naughty nauseous nice nostalgic peaceful pedantic pensive prickly reverent
ridiculous romantic sad scruffy serene sharp shrivelled sick silly sleepy small soggy special spontaneous
stoic stupefied suspicious tender thirsty tiny trusting voluminous wise zen
`
  .trim()
  .split(/\s+/);

const SCIENTISTS = `
agnesi albattani allen almeida ampere archimedes ardinghelli aryabhata austin avogadro babbage baekeland
banach bardeen bartik bassi becquerel bell bernard bhabha bhaskara blackwell bohr boltzmann booth borg bose
boyd brahmagupta brattain brazil brenner brown cajal cantor caravaggio carlsson carson celsius chandrasekhar
church colden cori coulomb cray crick curie curry curran cuvier dalembert darwin davinci dayhoff descartes
dijkstra dubinsky easley edison einstein ekeblad elion engelbart escher euclid euler faggin faraday fermat
fermi feynman fibonacci fourier franklin galileo gates gauss gautier gilbert goldberg goldstine goldwasser
golick goodall gutenberg hamilton hawking heisenberg heyrovsky hilbert hirsch hodgkin hoover hopper hugle
hypatia jang jennings jepsen joliot jones kalam kalman kare kay keller khorana kilby kimura kirch knuth koch
kowalevski lagrange lalande lamarck lamarr lamport laplace lattes lavoisier leakey leavitt legentil leibniz
lichterman linnaeus liskov lorenz lovelace lumiere magritte mahavira majorana mandelbrot marconi maxwell mayer
mccarthy mcclintock mclean mcnulty meitner mendel meninsky mercator mestorf meucci miescher minsky mirzakhani
monod montalcini morse murdock moriondo neumann newton nightingale nobel noether northcutt noyce ochoa panini
pare pareto pasteur pauling payne perlman pesquet picasso pike planck plateau poincare poisson poitras ptolemy
ramachandran raman ramanujan ride ritchie roentgen rosalind rubens rutherford saha salas sammet sanger sax
shannon shaw shirley shockley sinoussi snyder solvay spence stallman stone stonebraker swanson swartz swirles
tesla thompson torricelli torvalds tuckerman turing varahamihira venter visvesvaraya volhard volta waddington
watson wegener wescoff wiles williams wilson wing woese wozniak wright yalow yonath
`
  .trim()
  .split(/\s+/);

/** `elegant-curie`: an adjective and a scientist, as Nextflow names runs. */
export function runName(): string {
  const [i, j] = crypto.getRandomValues(new Uint32Array(2));
  return `${ADJECTIVES[i % ADJECTIVES.length]}-${SCIENTISTS[j % SCIENTISTS.length]}`;
}
