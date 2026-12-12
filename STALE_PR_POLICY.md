# Stale PR policy

## DRAFT (2026-11-30)

# Introduction

Currently (2026-11-30) the state of the [pull request tracker](https\://github.com/MDAnalysis/mdanalysis/pull) has many PRs that are inactive, and yet remain linked to different issues.

This complicates library development and maintenance, when we have to distinguish between PRs that are likely to be merged soon, from those that are unlikely to ever be merged (and that could be picked up by someone else). 

For example, when applying the \`black\` formatter, we had to distinguish between active PRs and stale ones so that the formatter could be safely run on files touched by the stale PRs.

This document attempts to formalize the distinction between active and stale PRs, and describes a policy regarding stale PRs (and perhaps in the future, stale issues).

With this, we're planning to achieve the following:

* clearly separate pull requests that are likely to be merged soon, from those that were attempted some time ago  
* empower new contributors to open new PRs regarding issues that were attempted previously  
* keep the attempted but abandoned PRs easily findable  
* give us a mechanism to communicate with original PR authors, that the issues they attempted can now be solved by someone else

# Implementation

The policy is operated by two [GitHub stale actions](https\://github.com/actions/stale) and, when necessary, core developers intervention.

## Pull Request Lifecycle:

* After 14 days without activity (commits, labels, comments), a reminder will be posted and the PR will be marked as *inactive.*   
* 14 days after the first warning, another warning message will be posted and the PR will be marked *stale*.  
* 7 days after a PR is marked as stale, it will be automatically closed if there is no additional activity.  
* Draft PRs and PRs marked by maintainers as “needs review” are exempt from the policy

## Re-opening:

* PRs closed by the stale policy can be reopened if they are still relevant  
* A *stale* PR can be opened by new code contributions or a new comment and a *closed* PR can be opened by commenting /reopen.

## Best Practices:

* Within reason, comment on and update your PRs regularly to prevent them from becoming stale. Note that, as per our [AI Policy](https://github.com/MDAnalysis/mdanalysis/blob/develop/AI_POLICY.md), comments are only permitted from humans.  
* Follow up promptly on stale warnings if the PR is still relevant  
* Maintainers and coredevs should mark PRs needing review as “needs review”

This policy helps us focus attention on active pull requests and maintain a clean project workspace.  
Feel free to contact maintainers with questions.

